"""PySide6 parameter dialog for MUSCLE v5 multiple sequence alignment."""

from __future__ import annotations

from PySide6.QtWidgets import (
    QComboBox,
    QDialog,
    QFormLayout,
    QHBoxLayout,
    QLabel,
    QPushButton,
    QSpinBox,
    QVBoxLayout,
)

from ..tools.aligners import MuscleOptions


class QtMuscleAlignDialog(QDialog):
    """Parameter configuration dialog for bundled/local MUSCLE v5."""

    def __init__(
        self,
        num_sequences: int,
        executable_path: str | None = None,
        parent=None,
    ):
        super().__init__(parent)
        self.result_options: MuscleOptions | None = None
        self.setWindowTitle("PyBioEdit (Qt) — Align with MUSCLE v5")
        self.resize(460, 290)

        root = QVBoxLayout(self)

        info_txt = (
            f"Aligning {num_sequences} sequence(s). "
            + (f"Binary: {executable_path}" if executable_path else "Binary: not found (configure in Preferences or bundle in pybioedit/bin).")
        )
        info_lbl = QLabel(info_txt, self)
        info_lbl.setWordWrap(True)
        root.addWidget(info_lbl)

        form = QFormLayout()

        self.alg_cb = QComboBox(self)
        self.alg_cb.addItem("PPP (-align) — High accuracy (recommended for <=100 seqs)", "align")
        self.alg_cb.addItem("Super5 (-super5) — Fast scalable alignment (>100 seqs)", "super5")
        self.alg_cb.setCurrentIndex(1 if num_sequences > 100 else 0)
        self.alg_cb.currentIndexChanged.connect(self._sync_alg_fields)
        form.addRow("Algorithm:", self.alg_cb)

        self.threads_sb = QSpinBox(self)
        self.threads_sb.setRange(0, 128)
        self.threads_sb.setSpecialValueText("Auto")
        self.threads_sb.setValue(0)
        form.addRow("CPU Threads:", self.threads_sb)

        self.perm_cb = QComboBox(self)
        self.perm_cb.addItem("None (default)", "none")
        self.perm_cb.addItem("abc", "abc")
        self.perm_cb.addItem("acb", "acb")
        self.perm_cb.addItem("bca", "bca")
        form.addRow("Guide-Tree Permutation:", self.perm_cb)

        self.perturb_sb = QSpinBox(self)
        self.perturb_sb.setRange(0, 99999)
        self.perturb_sb.setSpecialValueText("0 (off)")
        self.perturb_sb.setValue(0)
        form.addRow("Perturbation Seed:", self.perturb_sb)

        self.cons_sb = QSpinBox(self)
        self.cons_sb.setRange(0, 20)
        self.cons_sb.setValue(2)
        form.addRow("Consistency Iterations:", self.cons_sb)

        self.refine_sb = QSpinBox(self)
        self.refine_sb.setRange(0, 1000)
        self.refine_sb.setValue(100)
        form.addRow("Refinement Iterations:", self.refine_sb)

        root.addLayout(form)

        footer = QHBoxLayout()
        footer.addStretch(1)
        run_btn = QPushButton("Run MUSCLE v5", self)
        run_btn.setDefault(True)
        run_btn.clicked.connect(self._on_run)
        footer.addWidget(run_btn)
        cancel_btn = QPushButton("Cancel", self)
        cancel_btn.clicked.connect(self.reject)
        footer.addWidget(cancel_btn)
        root.addLayout(footer)

        self._sync_alg_fields()

    def _sync_alg_fields(self) -> None:
        is_ppp = (self.alg_cb.currentData() or "align") == "align"
        self.cons_sb.setEnabled(is_ppp)
        self.refine_sb.setEnabled(is_ppp)

    def _on_run(self) -> None:
        alg = self.alg_cb.currentData() or "align"
        perm = self.perm_cb.currentData() or "none"
        self.result_options = MuscleOptions(
            algorithm=alg,  # type: ignore[arg-type]
            threads=int(self.threads_sb.value()),
            perturb=int(self.perturb_sb.value()),
            perm=perm,  # type: ignore[arg-type]
            consiters=int(self.cons_sb.value()),
            refineiters=int(self.refine_sb.value()),
        )
        self.accept()
