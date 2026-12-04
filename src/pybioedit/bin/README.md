# External Alignment Executables (`pybioedit/bin`)

PyBioEdit automatically scans this directory (and OS subfolders `windows/`, `linux/`, `macos/`)
before falling back to the system `PATH`.

- **MUSCLE v5 (Bundled in CI releases)**: `muscle` (Linux/macOS) or `muscle.exe` (Windows)
- **MAFFT (Optional, User-Installed)**: `mafft` (Linux/macOS) or `mafft.bat` / `mafft.exe` (Windows)

On Linux/macOS, ensure binaries have executable permissions (`chmod +x`).
