# East Horrington original RAW recovery

Investigator chose to find original NEFs first on14December2026; do not proceed with rendered-TIFF polarization fitting. Existing independently identified stars retained for later use.

Search all mounted candidate roots by DateTimeOriginal rather than folder names or filesystem modified dates. Exact12 target timestamps from confirmed TIFF sequence June26 23:59:35 throughJune27 00:19:55,2018. ExpectedNikonD850,80s,ISO4000,f8; metadata matches require visual/reference reconciliation before mapping. No original RAW filename clues available. Prior scan under data/raw/skyimages found none.

Added src/find_paper1_easthorrington_nefs.py --roots PATH [PATH...] --output freshdir. Recursively inspects NEF/DNG EXIF headers without decoding image data, reports exact and nearby timestamps, hashes candidate files, checkpoints results, reports scan errors and duplicate/missing exposure matches. Reads original files only; no copying/deletion or automatic analyzer mapping. Default output data/processed/paper1_easthorrington_nef_search_01. Can run on EcoVis broad data mount or macOS mounted Archive with exifread available.

Previous Cottage originals were recovered from the Archive2018 date folders. For EastHorrington first check2018/2018-06-26 and2018/2018-06-27, but search metadata if folder organization differs. afp:// address must be mounted as a local folder before Python filesystem scanning.

Validation: syntax compiled and exact/near/outside date classification checks passed including midnight crossing. Full data/archive search requires user's mounted storage and has not run here.
