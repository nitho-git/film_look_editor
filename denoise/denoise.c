// Photo denoiser, compiled to WebAssembly (see build.sh).
// 1. Measures the noise of the photo itself: per brightness, per colour channel, per spatial
//    frequency and at four scales, because camera noise is clumpy and depends on brightness.
// 2. Cleans from coarse to fine. At each scale a first DCT estimate guides a second pass that
//    collects similar patches, and filters each stack jointly (BM3D style Wiener filter).
#define N 8
#define NL 4  //           // scales
#define NB 12           // brightness bins
#define FIX 1.08f
#define TR 95
#define TF 1.15f
#define THY 6.f
#define THC 7.5f
#define LIM 2.5f
#define DU .25f
#define WS 1.f
#define CS 1.0f
#define CAPY 1.3f
#define CAPC 2.f
#define QE 50
#define QG 20
#define CAP 9000        // sampled blocks per scale
typedef float v8 __attribute__((vector_size(32), aligned(4)));
typedef unsigned char u8;
#define EX __attribute__((visibility("default")))
#ifdef __wasm__
extern u8 __heap_base; static unsigned long hp;
static void *take(unsigned long n){ if(!hp) hp=((unsigned long)&__heap_base+63)&~63ul; unsigned long p=hp; hp=(hp+n+63)&~63ul;
  unsigned long have=__builtin_wasm_memory_size(0)*65536ul; if(hp>have) __builtin_wasm_memory_grow(0,(hp-have+65535)/65536); return (void*)p; }
static unsigned long mark(void){ if(!hp) take(1); return hp; } static void release(unsigned long m){ hp=m; }
void *memset(void*d,int c,unsigned long n){u8*p=d;while(n--)*p++=c;return d;}
void *memcpy(void*d,const void*s,unsigned long n){u8*p=d;const u8*q=s;while(n--)*p++=*q++;return d;}
#else
#include <stdlib.h>
#include <string.h>
static __thread u8 *base; static __thread unsigned long hp;
static void *take(unsigned long n){ if(!base) base=aligned_alloc(64,1ul<<31); void*p=base+hp; hp=(hp+n+63)&~63ul; return p; }
static unsigned long mark(void){ return hp; } static void release(unsigned long m){ hp=m; }
#endif
static inline float fsqrt(float x){return __builtin_sqrtf(x);}
static inline float fabs_(float x){return __builtin_fabsf(x);}

// ---- 8x8 orthonormal DCT ----
static const float C1=.49039264f,C2=.46193977f,C3=.41573481f,C4=.35355339f,C5=.27778512f,C6=.19134172f,C7=.09754516f;
static inline void transpose(v8*a){
  #define S(x,y,...) __builtin_shufflevector(x,y,__VA_ARGS__)
  v8 t[8],u[8];
  for(int i=0;i<4;i++){t[2*i]=S(a[2*i],a[2*i+1],0,8,2,10,4,12,6,14);t[2*i+1]=S(a[2*i],a[2*i+1],1,9,3,11,5,13,7,15);}
  for(int i=0;i<2;i++)for(int j=0;j<2;j++){u[4*i+j]=S(t[4*i+j],t[4*i+j+2],0,1,8,9,4,5,12,13);u[4*i+j+2]=S(t[4*i+j],t[4*i+j+2],2,3,10,11,6,7,14,15);}
  for(int j=0;j<4;j++){a[j]=S(u[j],u[j+4],0,1,2,3,8,9,10,11);a[j+4]=S(u[j],u[j+4],4,5,6,7,12,13,14,15);}
}
static inline void f1(v8*x){
  v8 s0=x[0]+x[7],s1=x[1]+x[6],s2=x[2]+x[5],s3=x[3]+x[4],d0=x[0]-x[7],d1=x[1]-x[6],d2=x[2]-x[5],d3=x[3]-x[4];
  v8 a=s0+s3,b=s1+s2,c=s0-s3,d=s1-s2;
  x[0]=(a+b)*C4;x[4]=(a-b)*C4;x[2]=c*C2+d*C6;x[6]=c*C6-d*C2;
  x[1]=d0*C1+d1*C3+d2*C5+d3*C7;x[3]=d0*C3-d1*C7-d2*C1-d3*C5;x[5]=d0*C5-d1*C1+d2*C7+d3*C3;x[7]=d0*C7-d1*C5+d2*C3-d3*C1;
}
static inline void i1(v8*x){
  v8 a=(x[0]+x[4])*C4,b=(x[0]-x[4])*C4,c=x[2]*C2+x[6]*C6,d=x[2]*C6-x[6]*C2;
  v8 s0=a+c,s3=a-c,s1=b+d,s2=b-d;
  v8 d0=x[1]*C1+x[3]*C3+x[5]*C5+x[7]*C7,d1=x[1]*C3-x[3]*C7-x[5]*C1-x[7]*C5,d2=x[1]*C5-x[3]*C1+x[5]*C7+x[7]*C3,d3=x[1]*C7-x[3]*C5+x[5]*C3-x[7]*C1;
  x[0]=s0+d0;x[7]=s0-d0;x[1]=s1+d1;x[6]=s1-d1;x[2]=s2+d2;x[5]=s2-d2;x[3]=s3+d3;x[4]=s3-d3;
}
static inline void dct(v8*x){f1(x);transpose(x);f1(x);transpose(x);}
static inline void idct(v8*x){i1(x);transpose(x);i1(x);transpose(x);}
static inline void load(v8*b,const float*p,int w){for(int i=0;i<8;i++)b[i]=*(const v8*)(p+i*w);}

// ---- colour planes ----
static void planes(const u8*s,int w,int h,float**c){ // orthonormal opponent colours
  for(long i=0;i<(long)w*h;i++){float r=s[i*4],g=s[i*4+1],b=s[i*4+2];c[0][i]=(r+g+b)*.57735027f;c[1][i]=(r-b)*.70710678f;c[2][i]=(r-2*g+b)*.40824829f;}
}
static void half(const float*a,int w,int h,float*o){int W=w/2,H=h/2;for(int y=0;y<H;y++)for(int x=0;x<W;x++){const float*p=a+2*y*(long)w+2*x;o[y*(long)W+x]=.25f*(p[0]+p[1]+p[w]+p[w+1]);}}

// ---- noise measurement ----
typedef struct {float g,e,m;float c[3][64];} Blk;
static Blk*blk[NL]; static int nblk[NL],skip[NL],cnt[NL];
static float sig[NL][3][NB][64];     // measured noise per DCT coefficient
static float use[NL][3][NB][64];     // the same, prepared for filtering
EX float*table(void){return &sig[0][0][0][0];}
EX int tableSize(void){return NL*3*NB*64;}
EX void*reserve(long n){return take(n);}
EX unsigned long mem_mark(void){return mark();}
EX void mem_release(unsigned long m){release(m);}
EX void est_begin(double pixels){for(int l=0;l<NL;l++){blk[l]=take(sizeof(Blk)*CAP);nblk[l]=cnt[l]=0;double b=pixels/64;for(int i=0;i<l;i++)b/=4;skip[l]=(int)(b/CAP)+1;}}
EX void est_add(const u8*rgba,int w,int h){
  unsigned long mk=mark(); float*c[3]; for(int k=0;k<3;k++)c[k]=take(4l*w*h); planes(rgba,w,h,c);
  for(int l=0;l<NL;l++){
    int bw=(w-3)/8,bh=(h-3)/8; if(bw<3||bh<3)break;
    float*mm=take(4l*bw*bh*3);
    for(int y=0;y<bh;y++)for(int x=0;x<bw;x++)for(int k=0;k<3;k++){float s=0;for(int j=0;j<8;j++)for(int i=0;i<8;i++)s+=c[k][(y*8+j+3)*(long)w+x*8+i+3];mm[(y*bw+x)*3+k]=s/64;}
    for(int y=0;y<bh;y++)for(int x=0;x<bw;x++){
      if(cnt[l]++%skip[l]||nblk[l]>=CAP)continue;
      Blk*b=&blk[l][nblk[l]++]; float*q=mm+(y*bw+x)*3; float g=0;int n=0;
      for(int j=-1;j<=1;j++)for(int i=-1;i<=1;i++){int X=x+i,Y=y+j;if(X<0||Y<0||X>=bw||Y>=bh)continue;float*r=mm+(Y*bw+X)*3;for(int k=0;k<3;k++){float d=r[k]-q[k];g+=d*d;}n++;}
      b->g=g/n;b->m=q[0]*.57735027f;b->e=0;
      for(int k=0;k<3;k++){v8 t[8];load(t,c[k]+(y*8+3)*(long)w+x*8+3,w);dct(t);for(int i=0;i<64;i++)b->c[k][i]=((float*)t)[i];for(int i=1;i<64;i++)b->e+=b->c[k][i]*b->c[k][i];}
    }
    if(l<NL-1)for(int k=0;k<3;k++){float*o=take(4l*(w/2)*(h/2));half(c[k],w,h,o);c[k]=o;}
    w/=2;h/=2;
  }
  release(mk);
}
static float nth(float*a,int n,int k){int l=0,r=n-1;while(l<r){float p=a[(l+r)/2];int i=l,j=r;while(i<=j){while(a[i]<p)i++;while(a[j]>p)j--;if(i<=j){float t=a[i];a[i]=a[j];a[j]=t;i++;j--;}}if(k<=j)r=j;else if(k>=i)l=i;else break;}return a[k];}
EX void est_end(void){
  float*t=take(4*CAP); int*id=take(4*CAP);
  for(int l=0;l<NL;l++){
    int ok[NB];
    for(int b=0;b<NB;b++){
      float lo=b*256.f/NB-6,hi=(b+1)*256.f/NB+6; int n=0;
      for(int i=0;i<nblk[l];i++)if(blk[l][i].m>=lo&&blk[l][i].m<hi)id[n++]=i;
      ok[b]=0; if(n<(l<2?60:24))continue;
      // calm surroundings first, then the calmer half of those: leaves noise, not texture
      for(int i=0;i<n;i++)t[i]=blk[l][id[i]].g; int q=n*QG/100<20?(n<20?n-1:20):n*QG/100; float gl=nth(t,n,q); int m=0;
      for(int i=0;i<n;i++)if(blk[l][id[i]].g<=gl)id[m++]=id[i];
      for(int i=0;i<m;i++)t[i]=blk[l][id[i]].e; float el=nth(t,m,m*QE/100); int z=0;
      for(int i=0;i<m;i++)if(blk[l][id[i]].e<=el)id[z++]=id[i];
      for(int k=0;k<3;k++)for(int c=0;c<64;c++){// trimmed RMS: unlike a median it survives JPEG, which rounds much of the noise to zero
        for(int i=0;i<z;i++){float v=blk[l][id[i]].c[k][c];t[i]=v*v;}int m2=z*TR/100;float lim2=nth(t,z,m2),v=0;for(int i=0;i<m2;i++)v+=t[i];(void)lim2;sig[l][k][b][c]=fsqrt(v/(m2?m2:1))*TF*FIX;}
      // shading and texture sit in the lowest frequencies: hold those near their neighbours
      for(int k=0;k<3;k++){float*q=sig[l][k][b],s=0;int n=0;for(int v=0;v<5;v++)for(int u=0;u<5;u++)if((u>v?u:v)>=3){s+=q[v*8+u]*q[v*8+u];n++;}float cap=fsqrt(s/n)*(k?CAPC:CAPY);
        for(int v=0;v<3;v++)for(int u=0;u<3;u++)if(q[v*8+u]>cap)q[v*8+u]=cap;}
      ok[b]=1;
    }
    for(int b=0;b<NB;b++)if(!ok[b]){int f=-1;for(int d=1;d<NB&&f<0;d++){if(b-d>=0&&ok[b-d]==1)f=b-d;else if(b+d<NB&&ok[b+d]==1)f=b+d;}
      for(int k=0;k<3;k++)for(int c=0;c<64;c++)sig[l][k][b][c]=f<0?0:sig[l][k][f][c];}
  }
}
static float dull(int u,int v){int r=u>v?u:v;return r<=1?DU:r==2?DU+.15f:r==3?DU+.4f>1?1:DU+.4f:1;} // coarse scales already cleaned these
EX void prepare(float gain){
  for(int l=0;l<NL;l++)for(int k=0;k<3;k++)for(int b=0;b<NB;b++){
    float cap=1e9f; if(l){float s=0;int n=0;for(int v=0;v<3;v++)for(int u=0;u<3;u++)if(u+v){float q=sig[l-1][k][b][v*8+u];s+=q*q;n++;}cap=fsqrt(s/n)*.5f*CS*(k?1.25f:1);}
    for(int c=0;c<64;c++){float s=sig[l][k][b][c];if(s>cap)s=sig[l][k][b][c]=cap;use[l][k][b][c]=s*gain*(!k&&l>1?.6f:1)*(l<NL-1?dull(c&7,c>>3):1)+.02f;}
  }
}
static inline void noise(int l,int k,float m,float*o){ // interpolated between brightness bins
  float p=m*NB/256.f-.5f;if(p<0)p=0;if(p>NB-1.001f)p=NB-1.001f;int i=(int)p;float f=p-i;const v8*a=(v8*)use[l][k][i],*b=(v8*)use[l][k][i+1];v8*q=(v8*)o;for(int j=0;j<8;j++){v8 s=a[j]*(1-f)+b[j]*f;q[j]=s*s;}
}

// ---- filtering of one scale ----
static const float KW[8]={.52f,.70f,.85f,.95f,.95f,.85f,.70f,.52f};
static void add(float*A,float*Wt,int w,const v8*b,float wt,int both){for(int j=0;j<8;j++){v8 k=*(const v8*)KW*(KW[j]*wt);*(v8*)(A+j*w)+=b[j]*k;if(both)*(v8*)(Wt+j*w)+=k;}}
#define KMAX 16
static void scale(float**c,int w,int h,int l,int step){
  if(w<16||h<16)return; unsigned long mk=mark(); long n=(long)w*h; float*P[3],*A[3],*Wt[3];
  for(int k=0;k<3;k++){P[k]=take(4*n);A[k]=take(4*n);Wt[k]=take(4*n);memset(A[k],0,4*n);memset(Wt[k],0,4*n);}
  // first estimate: thresholded DCT
  for(int y=0;;y+=step){if(y>h-8)y=h-8;for(int x=0;;x+=step){if(x>w-8)x=w-8;float m=0;
      for(int k=0;k<3;k++){v8 b[8];float s2[64];long o=y*(long)w+x;load(b,c[k]+o,w);dct(b);float*f=(float*)b;if(!k)m=f[0]*.125f*.57735027f;noise(l,k,m,s2);float left=s2[0]+1e-3f;
        float th=k?THC:THY;for(int i=1;i<64;i++){if(f[i]*f[i]<th*s2[i])f[i]=0;else left+=s2[i];}
        idct(b);add(A[k]+o,Wt[k]+o,w,b,1/left,1);}
      if(x==w-8)break;}if(y==h-8)break;}
  for(int k=0;k<3;k++)for(long i=0;i<n;i++){P[k][i]=A[k][i]/Wt[k][i];}
  for(int k=0;k<3;k++){memset(A[k],0,4*n);memset(Wt[k],0,4*n);}
  // second pass: stacks of similar patches, Wiener filter guided by the first estimate
  const int R=l?8:12;
  for(int y=0;;y+=step){if(y>h-8)y=h-8;for(int x=0;;x+=step){if(x>w-8)x=w-8;long o=y*(long)w+x;v8 r[8],r1[8];load(r,P[0]+o,w);load(r1,P[1]+o,w);
      float m=0;for(int j=0;j<8;j++)for(int i=0;i<8;i++)m+=r[j][i];m*=.57735027f/64;float s2[3][64];for(int k=0;k<3;k++)noise(l,k,m,s2[k]);
      float av=0;for(int i=1;i<64;i++)av+=s2[0][i];const float lim=av*LIM+64*.35f;
      float bd[KMAX];long bo[KMAX];int nb=1;bd[0]=-1;bo[0]=o;
      int y0=y-R<0?0:y-R,y1=y+R>h-8?h-8:y+R,x0=x-R<0?0:x-R,x1=x+R>w-8?w-8:x+R;
      for(int Y=y0+((y-y0)&1);Y<=y1;Y+=2)for(int X=x0+((x-x0)&1);X<=x1;X+=2){if(X==x&&Y==y)continue;long q=Y*(long)w+X;
        v8 s={0};for(int j=0;j<8;j+=2){v8 d=r[j]-*(v8*)(P[0]+q+j*w);s+=d*d;}float D=(s[0]+s[1]+s[2]+s[3]+s[4]+s[5]+s[6]+s[7])*2;
        float worst=nb==KMAX?bd[KMAX-1]:lim;if(D>=worst*1.0f)continue;
        v8 e={0};for(int j=1;j<8;j+=2){v8 d=r[j]-*(v8*)(P[0]+q+j*w);e+=d*d;}for(int j=0;j<8;j+=3){v8 d=r1[j]-*(v8*)(P[1]+q+j*w);e+=d*d*2.f;}
        D=D*.5f+e[0]+e[1]+e[2]+e[3]+e[4]+e[5]+e[6]+e[7];if(D>=worst)continue;
        int i=nb<KMAX?nb++:KMAX-1;while(i>1&&bd[i-1]>D){bd[i]=bd[i-1];bo[i]=bo[i-1];i--;}bd[i]=D;bo[i]=q;}
      int g=nb>=16?16:nb>=8?8:nb>=4?4:nb>=2?2:1;
      for(int k=0;k<3;k++){v8 p[KMAX][8],z[KMAX][8];
        for(int i=0;i<g;i++){load(p[i],P[k]+bo[i],w);dct(p[i]);load(z[i],c[k]+bo[i],w);dct(z[i]);}
        for(int s=g;s>1;s/=2){v8 t[KMAX][8];int H=s/2;for(int i=0;i<H;i++)for(int j=0;j<8;j++){t[i][j]=(p[2*i][j]+p[2*i+1][j])*.70710678f;t[H+i][j]=(p[2*i][j]-p[2*i+1][j])*.70710678f;}for(int i=0;i<s;i++)for(int j=0;j<8;j++)p[i][j]=t[i][j];
          for(int i=0;i<H;i++)for(int j=0;j<8;j++){t[i][j]=(z[2*i][j]+z[2*i+1][j])*.70710678f;t[H+i][j]=(z[2*i][j]-z[2*i+1][j])*.70710678f;}for(int i=0;i<s;i++)for(int j=0;j<8;j++)z[i][j]=t[i][j];}
        v8 left={0};const v8*sv=(const v8*)s2[k];
        for(int i=0;i<g;i++)for(int j=0;j<8;j++){v8 e=p[i][j]*p[i][j],W=e/(e+sv[j]*WS);if(!i&&!j)W[0]=1;z[i][j]*=W;left+=W*W*sv[j];}
        for(int s=2;s<=g;s*=2){v8 t[KMAX][8];int H=s/2;for(int i=0;i<H;i++)for(int j=0;j<8;j++){t[2*i][j]=(z[i][j]+z[H+i][j])*.70710678f;t[2*i+1][j]=(z[i][j]-z[H+i][j])*.70710678f;}for(int i=0;i<s;i++)for(int j=0;j<8;j++)z[i][j]=t[i][j];}
        float wt=1/(left[0]+left[1]+left[2]+left[3]+left[4]+left[5]+left[6]+left[7]+1e-3f);
        for(int i=0;i<g;i++){idct(z[i]);add(A[k]+bo[i],Wt[k]+bo[i],w,z[i],wt,1);}}
      if(x==w-8)break;}if(y==h-8)break;}
  for(int k=0;k<3;k++)for(long i=0;i<n;i++)if(Wt[k][i]>0)c[k][i]=A[k][i]/Wt[k][i];
  release(mk);
}
static void multi(float**c,int w,int h,int l,int step){
  if(l<NL-1&&w>=32&&h>=32){unsigned long mk=mark();int W=w/2,H=h/2;float*d[3],*e[3];
    for(int k=0;k<3;k++){d[k]=take(4l*W*H);e[k]=take(4l*W*H);half(c[k],w,h,d[k]);memcpy(e[k],d[k],4l*W*H);}
    multi(d,W,H,l+1,4);
    for(int k=0;k<3;k++){for(long i=0;i<(long)W*H;i++)d[k][i]-=e[k][i]; // smooth upsampling of the correction
      for(int y=0;y<h;y++){float fy=(y-.5f)*.5f;if(fy<0)fy=0;int j=(int)fy;if(j>H-2)j=H-2;fy-=j;if(fy>1)fy=1;const float*a=d[k]+j*(long)W,*b=a+W;
        for(int x=0;x<w;x++){float fx=(x-.5f)*.5f;if(fx<0)fx=0;int i=(int)fx;if(i>W-2)i=W-2;fx-=i;if(fx>1)fx=1;
          c[k][y*(long)w+x]+=(a[i]*(1-fx)+a[i+1]*fx)*(1-fy)+(b[i]*(1-fx)+b[i+1]*fx)*fy;}}}
    release(mk);}
  scale(c,w,h,l,step);
}
EX void run(u8*rgba,int w,int h,int step){ // in place, alpha untouched
  unsigned long mk=mark();float*c[3];for(int k=0;k<3;k++)c[k]=take(4l*w*h);planes(rgba,w,h,c);multi(c,w,h,0,step);
  for(long i=0;i<(long)w*h;i++){float a=c[0][i]*.57735027f,b=c[1][i]*.70710678f,d=c[2][i]*.40824829f,v[3]={a+b+d,a-2*d,a-b+d};for(int k=0;k<3;k++){float q=v[k]+.5f;rgba[i*4+k]=q<0?0:q>255?255:(u8)q;}}
  release(mk);
}
