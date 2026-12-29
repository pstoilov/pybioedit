"""Modal PySide6 dialog for creating or editing a SequenceAnnotation feature."""

from __future__ import annotations

from PySide6.QtGui import QColor
from PySide6.QtWidgets import (
    QColorDialog,
    QComboBox,
    QDialog,
    QFormLayout,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QMessageBox,
    QPushButton,
    QSpinBox,
    QVBoxLayout,
)

from ..constants import ANNOTATION_COLOR_PALETTE
from ..models import SequenceAnnotation


class QtAnnotationDialog(QDialog):
    """Modal dialog for creating or editing a SequenceAnnotation feature."""

    def __init__(
        self,
        seq_len: int,
        initial: SequenceAnnotation | None = None,
        default_start: int = 1,
        default_end: int = 10,
        parent=None,
    ):
        super().__init__(parent)
        self.seq_len = max(1, seq_len)
        self.result_annotation: SequenceAnnotation | None = None
        self._color_hex = initial.color if (initial and initial.color) else ANNOTATION_COLOR_PALETTE[0]

        self.setWindowTitle("Edit Feature Annotation" if initial else "Add Feature Annotation")
        self.resize(440, 340)

        root = QVBoxLayout(self)
        form = QFormLayout()

        self.label_ed = QLineEdit(initial.label if initial else "Feature", self)
        form.addRow("Short Label:", self.label_ed)

        self.name_ed = QLineEdit(initial.name if initial else "Feature", self)
        form.addRow("Full Name:", self.name_ed)

        self.cat_cb = QComboBox(self)
        self.cat_cb.setEditable(True)
        self.cat_cb.addItems(
            ["CDS", "ORF", "Promoter", "Terminator", "Primer", "Origin", "Resistance", "Exon", "Intron", "Recombination Site", "Misc"]
        )
        self.cat_cb.setCurrentText(initial.category if initial else "CDS")
        self.cat_cb.currentTextChanged.connect(self._on_category_changed)
        form.addRow("Category:", self.cat_cb)

        self.strand_cb = QComboBox(self)
        self.strand_cb.addItems(["+", "-", "*"])
        if initial is None:
            self.strand_cb.setCurrentText("+")
        elif initial.strand in ("+", "-"):
            self.strand_cb.setCurrentText(initial.strand)
        else:
            self.strand_cb.setCurrentText("*")
        form.addRow("Strand (+, -, * none):", self.strand_cb)

        coord_row = QHBoxLayout()
        self.start_sb = QSpinBox(self)
        self.start_sb.setRange(1, self.seq_len)
        self.start_sb.setValue(max(1, min(self.seq_len, initial.start if initial else default_start)))
        self.end_sb = QSpinBox(self)
        self.end_sb.setRange(1, self.seq_len)
        self.end_sb.setValue(max(1, min(self.seq_len, initial.end if initial else default_end)))
        coord_row.addWidget(QLabel("Start:", self))
        coord_row.addWidget(self.start_sb)
        coord_row.addWidget(QLabel("End:", self))
        coord_row.addWidget(self.end_sb)
        form.addRow("Coordinates (1-based):", coord_row)

        col_row = QHBoxLayout()
        self.color_ed = QLineEdit(self._color_hex, self)
        self.color_ed.setMaximumWidth(110)
        pick_btn = QPushButton("Pick Color...", self)
        pick_btn.clicked.connect(self._pick_color)
        col_row.addWidget(self.color_ed)
        col_row.addWidget(pick_btn)
        col_row.addStretch(1)
        form.addRow("Color:", col_row)

        self.notes_ed = QLineEdit(initial.notes if initial else "", self)
        form.addRow("Notes:", self.notes_ed)

        root.addLayout(form)

        bar = QHBoxLayout()
        bar.addStretch(1)
        ok_btn = QPushButton("Save Feature", self)
        ok_btn.setDefault(True)
        ok_btn.clicked.connect(self._on_ok)
        bar.addWidget(ok_btn)
        cancel_btn = QPushButton("Cancel", self)
        cancel_btn.clicked.connect(self.reject)
        bar.addWidget(cancel_btn)
        root.addLayout(bar)

    def _on_category_changed(self, cat: str) -> None:
        cats = ["CDS", "ORF", "Promoter", "Terminator", "Primer", "Origin", "Resistance", "Exon", "Intron", "Recombination Site", "Misc"]
        if cat in cats:
            self._color_hex = ANNOTATION_COLOR_PALETTE[cats.index(cat) % len(ANNOTATION_COLOR_PALETTE)]
            self.color_ed.setText(self._color_hex)

    def _pick_color(self) -> None:
        col = QColorDialog.getColor(QColor(self.color_ed.text().strip() or "#1565c0"), self, "Select Feature Color")
        if col.isValid():
            self._color_hex = col.name()
            self.color_ed.setText(self._color_hex)

    def _on_ok(self) -> None:
        lbl = self.label_ed.text().strip()
        if not lbl:
            QMessageBox.warning(self, "Missing Label", "Feature label cannot be empty.")
            return
        s1 = int(self.start_sb.value())
        e1 = int(self.end_sb.value())
        if e1 < s1:
            s1, e1 = e1, s1
        self.result_annotation = SequenceAnnotation(
            label=lbl,
            name=self.name_ed.text().strip() or lbl,
            start=s1,
            end=e1,
            category=self.cat_cb.currentText().strip() or "Misc",
            color=self.color_ed.text().strip() or "#1565c0",
            strand=(self.strand_cb.currentText() if self.strand_cb.currentText() in ("+", "-") else None),
            segments=[(s1, e1)],
            notes=self.notes_ed.text().strip(),
        )
        self.accept()
