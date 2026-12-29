# PyBioEdit Module & API Index

> **Auto-generated** by `scripts/generate_module_index.py`. Do not hand-edit; re-run the script after adding or refactoring modules.

**Snapshot totals:** `77` Python modules (`33,067` lines) in `src/pybioedit/`, `11` JavaScript modules (`1,257` lines) in `browser-extension/`.

---

## `src/pybioedit/ (root)` (8 files, 1,056 lines)

| Module | Lines | Summary | Public Classes & Functions |
| :--- | ---: | :--- | :--- |
| `src/pybioedit/__init__.py` | 3 | PyBioEdit: Cross-platform sequence alignment and Sanger trace editor. | — |
| `src/pybioedit/__main__.py` | 43 | Command-line entry point for launching PyBioEdit with optional files. | `build_arg_parser()`; `main(argv)` |
| `src/pybioedit/aligners.py` | 15 | Backward-compatible facade re-exporting aligner helpers from pybioedit.tools.aligners. | — |
| `src/pybioedit/connector_imports.py` | 229 | Translates browser extension /api/v1/import payloads into PyBioEdit ToolJobSpecs. | `build_import_job_spec(data, records)` |
| `src/pybioedit/connector_qt.py` | 91 | Qt main-thread adapter for the PyBioEdit local browser connector. | **ConnectorBridge** (start(), stop()) |
| `src/pybioedit/connector_server.py` | 198 | Lightweight loopback HTTP bridge for the PyBioEdit browser extension. | **ConnectorServer** (start(), stop()) |
| `src/pybioedit/constants.py` | 168 | Palettes, genetic code tables, feature types, and IUPAC translation maps. | — |
| `src/pybioedit/variant_caller.py` | 309 | Semi-global trace-to-reference aligner and secondary-peak heterozygote/SNP caller. | **VariantCall** (hgvs_like()); `semi_global_align(ref_seq, query_seq, match, mismatch, gap)`; `call_variants_against_reference(chrom, ref_sequence, secondary_ratio_threshold, min_phred)`; `format_variants_tsv(variants, ref_name, sample_name)` |

## `src/pybioedit/config/` (5 files, 843 lines)

| Module | Lines | Summary | Public Classes & Functions |
| :--- | ---: | :--- | :--- |
| `src/pybioedit/config/__init__.py` | 43 | Configuration, themes, and keyboard shortcut management. | — |
| `src/pybioedit/config/hidpi.py` | 56 | Toolkit-agnostic HiDPI scaling detection for Linux/Wayland, X11, and desktop displays. | `detect_display_dpi_scale()`; `resolve_effective_scale(ui_scale, auto_hidpi)` |
| `src/pybioedit/config/keybindings.py` | 304 | Dynamic keyboard shortcut definitions, validation, and conflict detection. | `validate_tk_shortcut(seq)`; `format_shortcut_display(tk_seq)`; `detect_shortcut_conflicts(bindings)`; `tk_shortcut_to_portable(tk_seq)`; `portable_to_tk_shortcut(portable)` |
| `src/pybioedit/config/preferences.py` | 222 | Persistent user preferences for appearance, color palettes, external tools, and shortcuts. | **UserPreferences** (resolved_ui_theme(), resolved_nuc_colors(), resolved_aa_colors(), get_tool_path(), clone(), to_dict(), +1 more); `get_preferences_path()`; `load_preferences(path)`; `save_preferences(prefs, path)` |
| `src/pybioedit/config/themes.py` | 218 | Color schemes and UI appearance themes for PyBioEdit. | — |

## `src/pybioedit/models/` (11 files, 5,133 lines)

| Module | Lines | Summary | Public Classes & Functions |
| :--- | ---: | :--- | :--- |
| `src/pybioedit/models/__init__.py` | 217 | Unified re-exports for PyBioEdit core data models. | — |
| `src/pybioedit/models/analysis.py` | 473 | Pure sequence and multiple-alignment analytical algorithms. | **OrfResult**; **AnnotatedTranslationTrack**; `compute_consensus(records)`; `compute_shannon_entropy(records)`; `find_six_frame_orfs(seq_str, initiation_mode, custom_start_codon, min_nt_length)`; `compute_annotated_translations(record, hidden_indices)`; `identity_gradient_bin(col_freq, threshold, num_bins)`; `compute_conservation_scores(records)`; `infer_sequence_type(records)` |
| `src/pybioedit/models/chromatogram.py` | 69 | Sanger chromatogram trace data model. | **ChromatogramData** (num_samples(), max_amplitude(), trimmed_sequence(), auto_trim_quality(), reverse_complement()) |
| `src/pybioedit/models/contig.py` | 76 | Data models for Overlap-Layout-Consensus (OLC) contig assembly. | **ContigAssemblyConfig**; **OverlapEdge** (score()); **AssembledContig** (num_reads(), length(), to_alignment_records()); **ContigAssemblyResult** |
| `src/pybioedit/models/gel.py` | 382 | Reusable, toolkit-agnostic gel electrophoresis simulation models and ladder registry. | **GelBand**; **GelLane**; **GelLadder**; **GelSimulationConfig**; `format_size_label(size, unit)`; `gel_resolution_limits(concentration_pct, matrix_type)`; `band_resolution_status(size, concentration_pct, matrix_type)`; `band_diffusion_scale(size, matrix_type)`; `simulate_mobility(size, concentration_pct, matrix_type)`; `compute_lane_band_intensities(raw_weights)`; `compute_probe_overlap_span(fragment_seq, probe_seq, min_seed)`; `build_ladder_lane(ladder)`; *+4 more funcs* |
| `src/pybioedit/models/map_layout.py` | 635 | Pure geometry layout solver & restriction enzyme filtering for linear and circular maps. | **MapFeatureArc**; **MapEnzymeTick**; **CircularMapLayout**; **LinearFeatureBox**; **LinearMapLayout**; `filter_restriction_sites(record, cutter_mode, overhang_filter, include_methylation_blocked, enzyme_names, use_biopython)`; `build_circular_map_layout(record, width, height, sites, visible_feature_indices)`; `build_linear_map_layout(record, width, height, sites, visible_feature_indices)` |
| `src/pybioedit/models/pcr.py` | 891 | Pure-Python virtual PCR simulation engine and gel-lane adapter. | **Primer** (full_sequence()); **PrimerSet**; **GenotypingSample**; **PrimerBindingSite**; **PcrAmplicon** (to_sequence_record()); `clean_dna_sequence(raw)`; `reverse_complement(seq)`; `primer_from_record(record)`; `extract_primers_from_annotations(record)`; `extract_primer_sets_from_annotations(record, *, default_set_name)`; `find_primer_binding_sites(template, primer, *, min_3prime_match, max_mismatches, max_3prime_mismatches)`; `simulate_pcr_reaction(templates, primer_set, *, max_amplicon_bp, min_amplicon_bp, min_3prime_match, max_mismatches, max_3prime_mismatches, isoform_name)`; `simulate_simple_pcr(template, primer_sets, *, split_pairs, **opts)`; *+8 more funcs* |
| `src/pybioedit/models/restriction.py` | 1178 | Pure-Python restriction enzyme catalog, scanner, category filter, and digest calculator. | **RestrictionEnzyme** (overhang(), effective_site_len(), is_degenerate(), is_type_iis(), is_palindromic(), cut_signature(), +1 more); **EnzymeScanResult** (all_sites()); **DigestFragment**; **DigestResult**; **DiagnosticDigestSuggestion** (digest_label(), sizes_a(), sizes_b()); `revcomp_iupac(seq)`; `iupac_to_regex(motif)`; `deduplicate_enzymes(enzymes)`; `get_enzyme_catalog(deduplicate_isoschizomers, use_biopython)`; `scan_restriction_enzymes(record, enzymes, deduplicate_isoschizomers, use_biopython)`; `enzyme_matches_category(enz, cut_count, category, max_cuts)`; `filter_enzymes_by_category(scan, category, max_cuts, cutting_only_for_site_categories)`; `search_enzymes(query, enzymes)`; *+5 more funcs* |
| `src/pybioedit/models/search.py` | 260 | Pure-Python sequence search engine supporting Exact, IUPAC Ambiguity, and Regex modes. | **SearchMatch**; `reverse_complement_iupac(seq)`; `iupac_to_regex(pattern, is_protein)`; `search_records(records, query, mode, search_forward, search_revcomp, target_indices, seq_type, ignore_gaps, overlapping)` |
| `src/pybioedit/models/sequence.py` | 680 | Core sequence, annotation, circular topology, and restriction site models. | **RestrictionSite**; **SequenceAnnotation** (is_primer(), resolved_segments(), clone(), ungapped_to_gapped_span()); **SequenceRecord** (from_str(), clone(), sequence_str(), ungapped_sequence_str(), ungapped_length(), is_circular(), +14 more) |
| `src/pybioedit/models/splicing.py` | 272 | Pure-Python genomic transcript & intron splicing utilities. | `is_transcript_annotation(ann, seg_count)`; `resolve_spliced_segments(ann, seq_len, intron_anns, single_exon_anns)`; `extract_spliced_isoforms(genomic_record)` |

## `src/pybioedit/controllers/` (4 files, 882 lines)

| Module | Lines | Summary | Public Classes & Functions |
| :--- | ---: | :--- | :--- |
| `src/pybioedit/controllers/__init__.py` | 7 | Toolkit-agnostic headless controllers for PyBioEdit editors and tools. | — |
| `src/pybioedit/controllers/alignment_controller.py` | 463 | Toolkit-agnostic AlignmentController managing sequence records, undo/redo, selection, and editing. | **AlignmentController** (max_cols(), push_undo(), undo(), redo(), mark_clean(), mark_dirty(), +16 more) |
| `src/pybioedit/controllers/seq_editor_controller.py` | 285 | Toolkit-agnostic SequenceEditorController for single-sequence editing, undo/redo, and annotations. | **SequenceEditorController** (push_undo(), undo(), redo(), mark_clean(), mark_dirty(), normalized_selection(), +9 more) |
| `src/pybioedit/controllers/trace_controller.py` | 127 | Toolkit-agnostic TraceController for Sanger chromatogram peak editing and trimming. | **TraceController** (infer_dominant_base_at_sample(), change_base_call(), add_base_at_sample(), delete_selected_peak(), reverse_complement(), auto_trim_quality(), +2 more) |

## `src/pybioedit/io/` (8 files, 3,586 lines)

| Module | Lines | Summary | Public Classes & Functions |
| :--- | ---: | :--- | :--- |
| `src/pybioedit/io/__init__.py` | 99 | Sequence, alignment, and chromatogram I/O helpers. | — |
| `src/pybioedit/io/alignment_export.py` | 419 | Paginated vector SVG graphics export for multiple sequence alignments. | **AlignmentGraphicOptions** (cols_per_line()); `compute_line_ungapped_bounds(seq_str, start_col, end_col)`; `render_alignment_graphic_svg_pages(records, options, page)`; `render_alignment_graphic_svg(records, options, page)`; `export_alignment_graphic_svg(path, records, options, page)` |
| `src/pybioedit/io/alignment_io.py` | 613 | Parsers and formatters for FASTA, Clustal, GenBank, PHYLIP, and SVG figures. | `resolve_genbank_feature_metadata(feat_key, qualifiers, color_idx)`; `parse_genbank(text)`; `format_genbank(records, seq_type)`; `parse_sequences(text)`; `format_fasta(records)`; `format_clustal(records)`; `render_alignment_svg(records, seq_type, shade_mode, threshold, reference_row)` |
| `src/pybioedit/io/gel_export.py` | 115 | Toolkit-agnostic vector SVG exporter for simulated gel electrophoresis images. | `render_gel_svg(lanes, config, width, height, title)` |
| `src/pybioedit/io/plasmid_export.py` | 361 | Toolkit-agnostic vector SVG renderer for circular and linear plasmid/feature maps. | `render_plasmid_map_svg(record, map_mode, width, height, cutter_mode, overhang_filter, include_methylation_blocked, show_enzymes, visible_feature_indices, table_feature_indices, selected_sites, non_cutting_enzymes, include_feature_table)` |
| `src/pybioedit/io/registry.py` | 710 | Unified file format registry with BioPython adapters and built-in multi-format parsers. | `detect_file_format(path)`; `format_supports_annotations(fmt_or_path)`; `biopython_to_pybioedit(bio_rec)`; `pybioedit_to_biopython(rec)`; `parse_fastq(text)`; `format_fastq(records)`; `parse_embl(text)`; `format_embl(records)`; *+8 more funcs* |
| `src/pybioedit/io/sequence_export.py` | 1006 | Page-scaled vector SVG, vector PDF, and raster PNG rendering for annotated sequences. | **PageSetup** (page_size_pt(), printable_area_pt(), sequence_box_pt()); **SequenceGraphicOptions** (scaled_metrics()); `compute_box_residues_per_line(box_width_pt, char_w, block_size, block_gap, coord_pad_pt, min_nt, max_nt)`; `sanitize_description_text(raw)`; `wrap_description_lines(text, max_width_pt, font_size)`; `render_annotated_sequence_svg(record, options, page)`; `render_annotated_sequence_pdf_bytes(record, options, page)`; `compute_page_count(record, options, page)`; `render_annotated_sequence_svg_pages(record, options, page)`; `render_annotated_sequence_png_bytes(record, options, page)`; *+1 more funcs* |
| `src/pybioedit/io/trace_io.py` | 263 | Binary parsers and writers for ABIF (.ab1/.abi) and Staden SCF (v2/v3) traces. | `parse_abif(raw, fallback_name)`; `parse_scf(raw, fallback_name)`; `encode_scf_v3(chrom)`; `load_chromatogram_file(path)`; `build_demo_chromatogram()` |

## `src/pybioedit/tools/` (19 files, 6,307 lines)

| Module | Lines | Summary | Public Classes & Functions |
| :--- | ---: | :--- | :--- |
| `src/pybioedit/tools/__init__.py` | 161 | Unified third-party local CLI and remote web API tool plugins. | `create_default_tool_registry()` |
| `src/pybioedit/tools/aligners.py` | 202 | Multiple-sequence alignment CLI tool plugins (MUSCLE v5 bundled, MAFFT optional). | **MuscleOptions** (build_v5_args()); **MafftOptions** (build_args()); **MultipleAlignerTool** (execute_in_workdir()); `find_aligner_executable(tool_name, configured_path)`; `run_cli_aligner(records, executable, cancel_event, muscle_options, mafft_options)` |
| `src/pybioedit/tools/base.py` | 208 | Declarative local CLI & remote API tool execution framework for PyBioEdit. | **ToolJobSpec**; **ToolJobResult**; **ToolCancelledError**; **BaseToolPlugin** (run()); **BaseLocalTool** (resolve_binary(), execute_in_workdir(), run()); `run_cancellable_subprocess(cmd, cwd, stdin_text, cancel_event, timeout_sec)` |
| `src/pybioedit/tools/contig_assembler.py` | 622 | Pure-Python Gapped Overlap-Layout-Consensus (OLC) assembler for small sequence sets. | `find_best_overlap(seq_a, seq_b, min_overlap, min_identity, max_shift_slack)`; `compute_pairwise_overlaps(records, config)`; `build_consensus_from_aligned_records(aligned_records, contig_name, threshold)`; `assemble_contigs(records, config)` |
| `src/pybioedit/tools/local_blast.py` | 447 | Local NCBI BLAST+ wrapper (makeblastdb + blastn/blastp/blastx) mapping hits to annotations. | **BlastHspDetail** (subject_start(), subject_end(), query_start(), query_end()); **LocalBlastTool** (execute_in_workdir()); `parse_blast_xml_hsp_details(xml_text, max_evalue, min_identity_pct)`; `parse_blast_xml_hits(xml_text, max_evalue, min_identity_pct)`; `format_blast_hsp_alignment(hsp, width)` |
| `src/pybioedit/tools/plannotate_tool.py` | 100 | pLannotate automated plasmid feature annotation wrapper. | **PlannotateTool** (execute_in_workdir()) |
| `src/pybioedit/tools/primer3_config.py` | 782 | Primer3 / Primer3Plus parameter schema, Boulder-IO serializer, and output parser. | **Primer3Config** (clone(), to_boulder_pairs(), to_boulder_io()); **PrimerOligoStats**; **PrimerSetStats**; **Primer3DesignStats**; `sanitize_dna_seq(raw)`; `format_intervals_for_primer3(intervals_1based, seq_len, first_base_index)`; `format_intervals_0based(intervals_1based, seq_len)`; `default_primer_name(seq_name, set_num, role)`; `build_boulder_io(record, cfg)`; `parse_boulder_output(boulder_text)`; `extract_primers_from_primer3_dict(res, seq_name, num_return, cfg)`; `extract_primer3_stats(res, num_return, cfg)` |
| `src/pybioedit/tools/primer3_tool.py` | 301 | Primer3 PCR primer & hybridization probe design wrapper (primer3-py or primer3_core CLI). | **Primer3Tool** (run(), execute_in_workdir()); `config_from_params(params, template_len)` |
| `src/pybioedit/tools/registry.py` | 131 | Tool binary discovery and plugin registry for local CLI and online API tools. | **ToolRegistry** (register(), get(), all_plugins(), local_plugins(), remote_plugins()); `get_external_bin_dir()`; `find_tool_executable(tool_name, configured_path, aliases)` |
| `src/pybioedit/tools/remote/__init__.py` | 71 | Remote web API tool clients (NCBI QBLAST, Entrez, UCSC, Addgene, Ensembl & UniProt). | — |
| `src/pybioedit/tools/remote/addgene.py` | 195 | Addgene plasmid sequence fetcher (GenBank .gbk / SnapGene .dna). | **AddgeneImportTool** (run()); `extract_addgene_sequence_links(html, base_url)` |
| `src/pybioedit/tools/remote/ensembl.py` | 377 | Ensembl REST API client for Gene, Transcript, Protein, and Genomic Region imports. | **EnsemblImportTool** (run()); `parse_ensembl_region(region_str)` |
| `src/pybioedit/tools/remote/http_client.py` | 85 | Shared HTTP requester factories and ID normalization helpers for remote API tools. | `make_bytes_requester(verify_ssl, user_agent, accept)`; `make_text_requester(verify_ssl, user_agent, accept)`; `make_json_requester(verify_ssl, user_agent)`; `normalize_id_list(raw_ids)` |
| `src/pybioedit/tools/remote/ncbi_blast.py` | 421 | NCBI QBLAST REST API client (PUT submission, RID status polling, XML HSP mapping). | **NcbiBlastOnlineTool** (run()); `parse_qblast_rid_info(html_or_text)`; `parse_qblast_status(status_text)`; `filter_blast_xml_by_accessions(xml_text, selected_accessions)`; `build_blast_hit_subject_annotation(hsp, color_idx)`; `fetch_ncbi_subject_record(hsp, program, prefs, requester, extra_hsps, max_full_len, flank_bp)`; `fetch_ncbi_subject_records(hsps, program, prefs, requester, progress_cb, cancel_event)` |
| `src/pybioedit/tools/remote/ncbi_entrez.py` | 229 | NCBI Entrez EFetch & ELink client for Nucleotide, Protein, and Gene records. | **NcbiEntrezTool** (run()); `normalize_entrez_ids(raw_ids)`; `resolve_gene_ids_to_nuccore(gene_ids, requester, link_mode, elink_url, email, api_key, max_records)` |
| `src/pybioedit/tools/remote/ssl_context.py` | 73 | Cross-platform TLS/SSL context builder with Windows CryptoAPI store loading & fallback. | `build_ssl_context(verify_ssl)`; `urlopen_with_ssl_fallback(req, timeout, verify_ssl)` |
| `src/pybioedit/tools/remote/ucsc_api.py` | 783 | UCSC Genome Browser REST API client (sequence & gene/annotation track fetcher). | **UcscTrackInfo**; **UcscGenomeBrowserTool** (run()); `is_excluded_ucsc_track(track_id, track_info)`; `parse_ucsc_rgb_color(raw, ignore_black)`; `shade_color_by_score(base_hex, score, min_score, max_score, min_intensity)`; `parse_ucsc_region(region_str, is_zero_based)`; `parse_ucsc_tracks_payload(payload, genome)`; `fetch_ucsc_genome_tracks(genome, prefs, fetcher, endpoint_url, use_cache)`; `extract_ucsc_item_score_value(item)`; `extract_ucsc_item_score(item)`; *+4 more funcs* |
| `src/pybioedit/tools/remote/uniprot.py` | 193 | UniProtKB REST API client for annotated protein sequence imports. | **UniProtImportTool** (run()); `normalize_uniprot_accessions(raw_ids)`; `parse_uniprot_entry_json(entry)` |
| `src/pybioedit/tools/vienna_rna.py` | 926 | Local ViennaRNA Package CLI wrapper (RNAfold, RNAalifold, RNAcofold, RNAplot). | **RnaFoldOptions** (from_params(), to_params(), build_cli_args()); **RnaBasePair**; **RnaStem**; **RnaFoldOutput**; **ViennaRnaTool** (resolve_binary(), run(), execute_in_workdir()); `find_viennarna_executable(binary_name, configured_path)`; `detect_viennarna_installation(configured_path)`; `get_viennarna_version(executable)`; `sanitize_rna_sequence(raw, keep_gaps)`; `parse_dot_bracket_pairs(sequence, structure)`; `extract_stems_from_pairs(pairs, min_length)`; `parse_rnafold_stdout(stdout, mode)`; `sanitize_rnaplot_svg(svg_text)`; *+3 more funcs* |

## `src/pybioedit/ui_qt/` (22 files, 15,260 lines)

| Module | Lines | Summary | Public Classes & Functions |
| :--- | ---: | :--- | :--- |
| `src/pybioedit/ui_qt/__init__.py` | 1 | PySide6 (Qt for Python) frontend for PyBioEdit. | — |
| `src/pybioedit/ui_qt/aligner_dialog.py` | 112 | PySide6 parameter dialog for MUSCLE v5 multiple sequence alignment. | **QtMuscleAlignDialog** |
| `src/pybioedit/ui_qt/alignment_canvas.py` | 803 | Virtualized QPainter alignment canvas backed by AlignmentController. | **QtAlignmentCanvas** (horizontalScrollBar(), ensure_cell_visible(), select_to_beginning(), select_to_end(), set_edit_mode(), set_preferences(), +12 more) |
| `src/pybioedit/ui_qt/alignment_print_window.py` | 383 | PySide6 Multiple Alignment Graphics Export & Live Preview Window. | **QtAlignmentPrintExportWindow** (build_page_setup(), adjust_size(), active_records(), build_options(), refresh_preview(), export_svg(), +2 more) |
| `src/pybioedit/ui_qt/contig_dialog.py` | 144 | PySide6 Contig Assembly (OLC) Dialog for Sanger & ONT reads. | **QtContigAssemblyDialog** (run_assembly()) |
| `src/pybioedit/ui_qt/digest_compare_window.py` | 446 | PySide6 Compare Two Sequences by Restriction Digest Window. | **QtDigestCompareWindow** (refresh_icons(), open_ladder_manager(), open_custom_pool_selector(), reset_auto_pool(), add_custom_digest(), run_comparison(), +2 more) |
| `src/pybioedit/ui_qt/digest_window.py` | 524 | PySide6 Restriction Digest & Simulated Gel Electrophoresis Window. | **QtRestrictionDigestWindow** (refresh_icons(), open_sequence_selector(), open_enzyme_selector(), open_ladder_manager(), recompute_digest(), export_gel_svg(), +1 more) |
| `src/pybioedit/ui_qt/enzyme_selector.py` | 475 | Reusable PySide6 Restriction Enzyme Selector widget and dialog. | **QtEnzymeSelectorWidget** (scan_result(), deduplicate_isoschizomers(), selected_enzymes(), selected_cutting_enzymes(), selected_non_cutting_enzymes(), set_record(), +3 more); **QtEnzymeSelectorDialog** (selected_enzymes(), selected_cutting(), selected_non_cutting(), deduplicate_isoschizomers()) |
| `src/pybioedit/ui_qt/find_dialog.py` | 274 | Reusable non-modal PySide6 Find dialog for Alignment and Sequence Editor windows. | **QtFindDialog** (open_with_query(), find_next(), find_previous()) |
| `src/pybioedit/ui_qt/gel_canvas.py` | 435 | Reusable PySide6 Gel Electrophoresis Canvas and Custom Size Standard Manager. | **QtGelCanvas** (set_data(), set_selected_band(), paintEvent(), mouseMoveEvent(), mousePressEvent()); **QtCustomLadderDialog** |
| `src/pybioedit/ui_qt/icons.py` | 310 | Centralized theme-aware custom SVG + QtAwesome (MDI6) icon registry and QIcon loader. | `get_app_icon_path()`; `get_custom_svg_icon_path(action_key)`; `get_app_icon()`; `is_dark_ui_theme(theme_name)`; `resolve_icon_colors(theme_name)`; `apply_qt_theme_palette(app, theme_name)`; `get_qicon(action_key, color, color_disabled, theme_name)` |
| `src/pybioedit/ui_qt/main_window.py` | 1994 | PySide6 QMainWindow shell for PyBioEdit with QtAwesome toolbar icons and full alignment parity. | **QtEntropyPlotDialog** (refresh_icons()); **QtMainWindow** (refresh_icons(), dragEnterEvent(), dragMoveEvent(), dropEvent(), closeEvent(), open_records_or_reuse(), +58 more); `build_connector_selection_payload(windows, active_window, doc_id)`; `launch_qt_app(files)` |
| `src/pybioedit/ui_qt/pcr_window.py` | 1953 | PySide6 Unified Virtual PCR & Gel Simulation Window (Plan 001 Milestone M3). | **QtVirtualPcrWindow** (set_workflow_mode(), current_workflow_mode(), run_simulation(), open_selected_amplicons(), open_fused_intermediate(), open_spliced_isoforms(), +6 more); `parse_primers_text(raw_text)` |
| `src/pybioedit/ui_qt/plasmid_map_window.py` | 871 | PySide6 Plasmid / Feature Map Window with non-overlapping labels, feature/enzyme tables, and SVG export. | **QtMapFeatureSelectionDialog** (map_visible_indices(), table_visible_indices()); **QtPlasmidMapWindow** (refresh_icons(), open_feature_selector(), open_enzyme_selector(), adjust_zoom(), set_zoom(), export_svg(), +1 more) |
| `src/pybioedit/ui_qt/preferences_dialog.py` | 350 | PySide6 tabbed Preferences dialog for Appearance, Color Schemes, External Tools, and Shortcuts. | **QtPreferencesDialog** |
| `src/pybioedit/ui_qt/primer3_dialog.py` | 814 | PySide6 5-tab Primer3 Options Dialog matching the Tkinter Primer3Plus layout. | **QtPrimer3MainTab** (set_record(), reset_from_config(), apply_to_config()); **QtPrimer3Dialog** |
| `src/pybioedit/ui_qt/rna_fold_dialog.py` | 905 | Interactive PySide6 dialog for ViennaRNA secondary structure prediction. | **QtViennaRnaDialog** (build_options(), reset_defaults(), run_folding(), replot_with_rnaplot()) |
| `src/pybioedit/ui_qt/seq_editor_window.py` | 1479 | PySide6 SequenceEditorWindow backed by SequenceEditorController. | **QtAnnotationDialog**; **QtSequenceEditorWindow** (refresh_icons(), select_feature_sequence(), add_feature_at(), edit_annotation_at(), delete_annotation_at(), add_feature_dialog(), +4 more) |
| `src/pybioedit/ui_qt/sequence_print_window.py` | 471 | PySide6 Print / Graphical Export Window matching Tkinter's SequencePrintExportWindow with live preview. | **QtFeatureVisibilityDialog**; **QtSequencePrintExportWindow** (refresh_icons(), adjust_zoom(), adjust_size(), open_feature_visibility_dialog(), build_page_setup(), build_graphic_options(), +2 more) |
| `src/pybioedit/ui_qt/six_frame_window.py` | 249 | PySide6 Sorted Six-Frame Translation Options & ORF Results Window. | **QtSixFrameOptionsDialog**; **QtSortedSixFrameWindow** |
| `src/pybioedit/ui_qt/tool_dialogs.py` | 1431 | PySide6 parameter forms, async QThread job runner, BLAST alignment viewer, and UCSC track search. | **QtToolParameterDialog**; **QtBlastAlignmentViewerDialog**; **QtToolJobRunnerDialog** (reset_ucsc_score_filters(), select_all_ucsc_features(), deselect_all_ucsc_features(), selected_ucsc_annotation_indices(), get_primer_name()) |
| `src/pybioedit/ui_qt/trace_window.py` | 836 | PySide6 Sanger Chromatogram Viewer & Variant Caller backed by TraceController. | **QtVariantCallerDialog** (run_variant_calling(), apply_iupac_to_trace(), export_tsv()); **QtChromatogramWindow** (closeEvent(), refresh_icons(), load_trace_path(), open_trace(), dragEnterEvent(), dragMoveEvent(), +5 more) |

## `browser-extension/` (11 JS files, 1,257 lines)

| File | Lines | Notes | Top-Level Functions |
| :--- | ---: | :--- | :--- |
| `browser-extension/background.js` | 78 | — | `apiRequest(path, options = {})`, `updateTabBadge(tabId, msg)` |
| `browser-extension/content.js` | 54 | — | `getMatchingTranslator()`, `notifyPageStatus()` |
| `browser-extension/popup/popup.js` | 223 | — | `setLog(msg, kind = "")`, `updateSelectionPreview()`, `refreshSelection(docId = "")`, `init()`, `doInject(mode)` |
| `browser-extension/translators/addgene.js` | 193 | Translator `addgene` | — |
| `browser-extension/translators/common.js` | 31 | — | — |
| `browser-extension/translators/ensembl.js` | 266 | Translator `ensembl` | — |
| `browser-extension/translators/ncbi_blast.js` | 70 | Translator `ncbi_blast` | `getSelectedBlastAccessions(doc)` |
| `browser-extension/translators/ncbi_entrez.js` | 86 | Translator `ncbi_entrez` | — |
| `browser-extension/translators/ncbi_gene.js` | 92 | Translator `ncbi_gene` | — |
| `browser-extension/translators/ucsc.js` | 76 | Translator `ucsc` | — |
| `browser-extension/translators/uniprot.js` | 88 | Translator `uniprot` | — |
