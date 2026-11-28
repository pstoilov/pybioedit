"""GUI tests for Step 2: BlastAlignmentViewerDialog and batch BLAST subject retrieval."""

from __future__ import annotations

import unittest

from pybioedit.config.preferences import UserPreferences
from pybioedit.models import SequenceRecord
from pybioedit.tools import NcbiBlastOnlineTool, ToolJobResult, ToolJobSpec, parse_blast_xml_hits
try:
    from .test_phase3_blast_alignment_fetch import SAMPLE_BLAST_XML, SAMPLE_GB_1, SAMPLE_GB_2
except ImportError:
    from test_phase3_blast_alignment_fetch import SAMPLE_BLAST_XML, SAMPLE_GB_1, SAMPLE_GB_2


class _MockInstantBlastPlugin(NcbiBlastOnlineTool):
    def run(self, spec, prefs=None, cancel_event=None, progress_cb=None):
        ann_map, rows = parse_blast_xml_hits(SAMPLE_BLAST_XML, max_evalue=1e-3)
        return ToolJobResult(
            tool_id=self.tool_id,
            success=True,
            summary="Mock NCBI BLAST complete.",
            added_annotations=ann_map,
            columns=[
                "Query",
                "Subject",
                "Query Span",
                "Strand",
                "Identity",
                "Align Len",
                "E-value",
                "Bit Score",
                "Description",
            ],
            tabular_rows=rows,
            raw_stdout=SAMPLE_BLAST_XML,
        )


class TestBlastAlignmentDialogStep2(unittest.TestCase):
    def test_view_alignment_and_retrieve_single_and_multiple_subjects(self) -> None:
        try:
            import tkinter as tk
            from pybioedit.ui.tool_dialogs import BlastAlignmentViewerDialog, ToolJobRunnerDialog
        except Exception as exc:
            self.skipTest(f"Tkinter unavailable: {exc}")
        try:
            root = tk.Tk()
            root.withdraw()
        except tk.TclError as exc:
            self.skipTest(f"No display available: {exc}")

        runner = None
        viewer = None
        opened_batches: list[tuple[list[SequenceRecord], str]] = []
        applied_ann_maps: list[dict] = []

        def mock_requester(url: str, _data: bytes | None, _timeout: float) -> str:
            if "id=NM_001001" in url:
                return SAMPLE_GB_1
            if "id=NM_002002" in url:
                return SAMPLE_GB_2
            raise RuntimeError(f"Unexpected URL: {url}")

        try:
            rec = SequenceRecord.from_str("MyQuery", "ACGTACGTACGTACGTACGT")
            spec = ToolJobSpec(
                tool_id="ncbi_blast",
                records=[rec],
                target_record_index=0,
                params={"program": "blastn", "evalue": 1e-3, "min_identity": 0.0},
            )
            plugin = _MockInstantBlastPlugin()
            runner = ToolJobRunnerDialog(
                root,
                plugin=plugin,
                spec=spec,
                preferences=UserPreferences(),
                on_apply_annotations=lambda amap: applied_ann_maps.append(amap),
                on_open_new_records=lambda recs, title: opened_batches.append((recs, title)),
            )
            # Directly finish with mock result to avoid background thread timing races
            res = plugin.run(spec)
            runner._on_finished(res)
            runner.update_idletasks()

            self.assertEqual(len(runner._blast_hsps), 3)
            assert runner._tree is not None

            # Verify Primer3-specific button is absent and BLAST query annotation button is present
            btn_texts = [
                str(child.cget("text"))
                for child in runner.action_bar.winfo_children()
                if isinstance(child, tk.Widget) and "text" in child.keys()
            ]
            self.assertNotIn("Apply Selected Set(s) to Sequence", btn_texts)
            self.assertIn("Annotate Query with Selected Hit Position(s)", btn_texts)

            # Select rows 0 and 1 and annotate the query with those hit positions
            runner._tree.selection_set(("0", "1"))
            added_cnt = runner.annotate_query_with_selected_hits()
            self.assertEqual(added_cnt, 2)
            self.assertEqual(len(applied_ann_maps), 1)
            q_anns = applied_ann_maps[0].get("MyQuery", [])
            self.assertEqual(len(q_anns), 2)
            self.assertEqual({(a.start, a.end) for a in q_anns}, {(1, 20), (25, 40)})

            # Select first row and open pairwise alignment viewer
            runner._tree.selection_set("0")
            viewer = runner.open_selected_blast_alignment(requester=mock_requester)
            self.assertIsInstance(viewer, BlastAlignmentViewerDialog)
            assert viewer is not None
            aln_txt = viewer.aln_text.get("1.0", tk.END)
            self.assertIn("ACGTACGTACGTACGTACGT", aln_txt)
            self.assertIn("ACGTACGTACGTACGTACGA", aln_txt)

            # Retrieve single annotated subject from the alignment viewer
            fetched_single = viewer.retrieve_annotated_subject(open_in_new_window=True, sync=True)
            self.assertIsNotNone(fetched_single)
            assert fetched_single is not None
            self.assertEqual(fetched_single.name, "NM_001001")
            self.assertTrue(any(a.category == "BLAST Hit" for a in fetched_single.annotations))
            self.assertEqual(len(opened_batches), 1)

            # Select all 3 rows in the BLAST results table and batch-retrieve annotated subjects
            runner._tree.selection_set(("0", "1", "2"))
            fetched_batch = runner.retrieve_selected_blast_subjects(
                open_in_new_window=True, requester=mock_requester, sync=True
            )
            self.assertEqual(len(fetched_batch), 2)
            self.assertEqual(len(opened_batches), 2)
            nm1_blast = [a for a in fetched_batch[0].annotations if a.category == "BLAST Hit"]
            self.assertEqual(len(nm1_blast), 2)
        finally:
            for w in (viewer, runner):
                if w is not None:
                    try:
                        w.withdraw()
                        w.update_idletasks()
                        w.destroy()
                    except tk.TclError:
                        pass
            try:
                root.update_idletasks()
                root.quit()
                root.destroy()
            except tk.TclError:
                pass


if __name__ == "__main__":
    unittest.main()
