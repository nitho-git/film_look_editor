# film_look_editor

A single web page that applies one film look to several photos or camera RAW files at once.

Open it here: https://nitho-git.github.io/film_look_editor/

- **Private by design:** photos are processed in the browser and never uploaded.
- **RAW:** uses the camera picture stored in the file. DNG files can also be developed from the sensor data (uncompressed and lossless DNG only).
- **Adjustments:** overall strength, tone, film colour, local adjustment, highlights, vignette, denoise and grain. All apply to every open photo.
- **Denoise:** measures the noise of each photo, then rebuilds it from similar patches (BM3D style, at four scales). Up to 100 % keeps fine texture, up to 200 % cleans harder. Needs iOS 16.4 or later, or a current desktop browser.
- **Zoom:** shows the picture at 100 % to judge noise and detail.
- **Saving:** JPEG or PNG, as single pictures or as one ZIP file. On phones, single pictures open in the share menu, so they can go straight to the photo library. Phones and tablets save at up to 16 megapixels.

## Files

- `index.html`: the complete editor. It also works offline when opened in a desktop browser.
- `denoise/`: source of the denoiser and the script that compiles it into `index.html`.
- `film-look.cube`: the colours as a lookup table for other programs, without the local adjustment, vignette and grain.
