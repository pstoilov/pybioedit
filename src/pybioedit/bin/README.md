# External Alignment Executables (`pybioedit/bin`)

Place external multiple-sequence alignment binaries in this folder so PyBioEdit
can detect and run them automatically without requiring system `PATH` edits:

- **MAFFT**: `mafft` (Linux/macOS) or `mafft.bat` / `mafft.exe` (Windows)
- **MUSCLE**: `muscle` (Linux/macOS) or `muscle.exe` (Windows)
- **Clustal Omega**: `clustalo` (Linux/macOS) or `clustalo.exe` (Windows)

Subfolders per OS (`windows/`, `linux/`, `macos/`) are also scanned automatically.
On Unix-like systems, ensure binaries have executable permissions (`chmod +x`).
