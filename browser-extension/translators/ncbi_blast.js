globalThis.PyBioEditTranslators = globalThis.PyBioEditTranslators || [];

function getSelectedBlastAccessions(doc) {
  const checked = doc.querySelectorAll(
    "input[name='getSeqGi']:checked, input.cb:checked, input[type='checkbox'][name='getSeqGi']:checked"
  );
  const accs = [];
  for (const el of checked) {
    const val = String(el.value || el.getAttribute("data-acc") || "").trim();
    if (val && !accs.includes(val)) {
      accs.push(val);
    }
  }
  return accs;
}

globalThis.PyBioEditTranslators.push({
  id: "ncbi_blast",
  label: "NCBI BLAST",
  badge: "BLST",
  matches: (url) => /^https:\/\/blast\.ncbi\.nlm\.nih\.gov\/Blast\.cgi/i.test(url),

  detect: (doc, url) => {
    const params = new URL(url).searchParams;
    const rid = params.get("RID") || doc.querySelector("input[name='RID']")?.value || "";
    const program = (
      params.get("PROGRAM") ||
      doc.querySelector("input[name='PROGRAM']")?.value ||
      "blastn"
    ).toLowerCase();
    const canInject = Boolean(doc.querySelector("#seq"));
    const injectMolecule = program === "blastp" || program === "tblastn" ? "protein" : "dna";
    const selectedAccs = rid ? getSelectedBlastAccessions(doc) : [];
    const extractLabel = rid
      ? (selectedAccs.length > 0
          ? `Import ${selectedAccs.length} Selected BLAST Hit(s) (${rid})`
          : `Import All BLAST Hits (${rid})`)
      : "Import BLAST Hits";
    return {
      canInject,
      supportsMultiple: true,
      injectMolecule,
      canExtract: Boolean(rid),
      extractLabel
    };
  },

  inject: (doc, selection, mode = "replace") => {
    const box = doc.querySelector("#seq");
    if (!box) return false;
    const val = selection.fasta || selection.active?.fasta || selection.sequence || "";
    if (globalThis.PyBioEditTranslatorUtils?.applyTextareaValue) {
      return globalThis.PyBioEditTranslatorUtils.applyTextareaValue(box, val, mode);
    }
    box.value = mode === "append" && box.value.trim() ? `${box.value.trimEnd()}\n${val}` : val;
    box.dispatchEvent(new Event("input", { bubbles: true }));
    return true;
  },

  extract: (doc, url) => {
    const params = new URL(url).searchParams;
    const rid = params.get("RID") || doc.querySelector("input[name='RID']")?.value || null;
    const program = params.get("PROGRAM") || doc.querySelector("input[name='PROGRAM']")?.value || "blastn";
    const selectedAccessions = getSelectedBlastAccessions(doc);
    return {
      source: "ncbi_blast",
      page_url: url,
      action: "open_new",
      payload: {
        rid,
        program,
        selected_accessions: selectedAccessions
      }
    };
  }
});
