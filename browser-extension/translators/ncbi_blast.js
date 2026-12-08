globalThis.PyBioEditTranslators = globalThis.PyBioEditTranslators || [];

globalThis.PyBioEditTranslators.push({
  id: "ncbi_blast",
  label: "NCBI BLAST",
  matches: (url) => /^https:\/\/blast\.ncbi\.nlm\.nih\.gov\/Blast\.cgi/i.test(url),

  detect: (doc, url) => {
    const rid = new URL(url).searchParams.get("RID") || doc.querySelector("input[name='RID']")?.value;
    return {
      canInject: Boolean(doc.querySelector("#seq")),
      canExtract: Boolean(rid)
    };
  },

  inject: (doc, selection) => {
    const box = doc.querySelector("#seq");
    if (!box) return false;
    box.value = selection.fasta || selection.active?.fasta || selection.sequence || "";
    box.dispatchEvent(new Event("input", { bubbles: true }));
    return true;
  },

  extract: (doc, url) => {
    const params = new URL(url).searchParams;
    const rid = params.get("RID") || doc.querySelector("input[name='RID']")?.value || null;
    const program = params.get("PROGRAM") || doc.querySelector("input[name='PROGRAM']")?.value || "blastn";
    return {
      source: "ncbi_blast",
      page_url: url,
      action: "open_new",
      payload: { rid, program }
    };
  }
});
