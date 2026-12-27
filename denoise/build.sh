#!/bin/sh
# Compiles the denoiser and embeds it in index.html (needs clang, wasm-ld and python3).
set -e
cd "$(dirname "$0")"
clang --target=wasm32 -O3 -msimd128 -mbulk-memory -ffast-math -fno-builtin -nostdlib -fvisibility=hidden -w \
  -Wl,--no-entry -Wl,--export-dynamic -Wl,--strip-all -Wl,-z,stack-size=1048576 -Wl,--max-memory=1073741824 -o denoise.wasm denoise.c
python3 - <<'PY'
import base64,re
s=open('../index.html').read()
t='<script id="dnwasm" type="text/plain">'+base64.b64encode(open('denoise.wasm','rb').read()).decode()+'</script>'
s,n=re.subn(r'<script id="dnwasm" type="text/plain">[^<]*</script>',lambda m:t,s); assert n==1
open('../index.html','w').write(s)
PY
rm denoise.wasm
