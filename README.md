# FASTA File Analyser — Browser Edition

This repository contains a static, browser-based FASTA analyser suitable for GitHub Pages.

## Publish on GitHub Pages

1. Copy the contents of this folder into the root of your existing repository.
2. Keep `index.html`, `style.css`, and `app.js` together in the repository root.
3. Commit and push the changes.
4. In GitHub, open **Settings → Pages** and publish from `main` / `/(root)`.
5. Open the Pages URL. Hard-refresh if an older version is cached.

## Features in this browser edition

- Multi-FASTA parsing and file upload / pasted sequence input
- Nucleotide composition, GC%, AT%, skew and approximate melting temperature
- Complement, reverse complement and DNA-to-RNA transcription
- Codon counts and RSCU estimates
- Six-frame translation with selectable genetic code
- Start-to-stop ORF detection on both strands
- A selected restriction-enzyme scan
- Basic CpG-window screening
- Approximate molecular weight and GRAVY for the longest translated frame
- CSV summary and HTML report export

## Important implementation note

This browser edition runs its analysis logic in JavaScript so it works on GitHub Pages without a server. The original `main.cpp` is preserved as the downloadable C++ command-line implementation. This release does **not** compile or execute `main.cpp` as WebAssembly, and some browser-edition calculations are simplified implementations. In particular, protein pI/net charge, comprehensive motif scanning, full CpG island algorithm parity, and exact equivalence with every C++ report are not implemented here.

For production/research use, validate results against established tools and the original C++ program. This is an educational analysis tool, not a clinical diagnostic system.
