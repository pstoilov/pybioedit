globalThis.PyBioEditTranslators = globalThis.PyBioEditTranslators || [];

(function () {
  function detectDb(url) {
    return /^https:\/\/(?:www\.)?ncbi\.nlm\.nih\.gov\/protein(?:\/|$|\?)/i.test(url)
      ? "protein"
      : "nuccore";
  }

  function extractIds(doc, url) {
    const ids = [];
    const add = (val) => {
      const clean = (val || "").trim();
      if (clean && !ids.includes(clean)) ids.push(clean);
    };

    // 1. Checked items on NCBI search results pages
    const checked = doc.querySelectorAll("input[type='checkbox'][name$='.uid']:checked");
    for (const cb of checked) {
      add(cb.value);
    }
    if (ids.length > 0) return ids;

    // 2. Single-record accession in URL path (e.g., /nuccore/NM_000546.6 or /protein/NP_000537.3)
    const parsed = new URL(url);
    const pathMatch = parsed.pathname.match(/^\/(?:nuccore|nucleotide|protein)\/([A-Za-z0-9_.]+)\/?$/i);
    if (pathMatch && !["advanced", "limits", "term"].includes(pathMatch[1].toLowerCase())) {
      add(pathMatch[1]);
    }

    // 3. Fallback: ncbi_uidlist meta tag on single-record pages
    if (ids.length === 0) {
      const meta = doc.querySelector("meta[name='ncbi_uidlist']");
      if (meta?.content) {
        for (const part of meta.content.split(/[,\s]+/)) {
          add(part);
        }
      }
    }

    return ids;
  }

  globalThis.PyBioEditTranslators.push({
    id: "ncbi_entrez",
    label: "NCBI Nucleotide / Protein",
    matches: (url) =>
      /^https:\/\/(?:www\.)?ncbi\.nlm\.nih\.gov\/(nuccore|nucleotide|protein)(?:\/|$|\?)/i.test(url),

    detect: (doc, url) => ({
      canInject: false,
      canExtract: extractIds(doc, url).length > 0
    }),

    inject: () => false,

    extract: (doc, url) => {
      const db = detectDb(url);
      const ids = extractIds(doc, url);
      const params = new URL(url).searchParams;
      const fromParam = params.get("from");
      const toParam = params.get("to");
      const strandParam = params.get("strand");

      const payload = { db, ids };
      if (fromParam && /^\d+$/.test(fromParam)) payload.seq_start = Number(fromParam);
      if (toParam && /^\d+$/.test(toParam)) payload.seq_stop = Number(toParam);
      if (strandParam === "1" || strandParam === "2") payload.strand = strandParam;

      return {
        source: db === "protein" ? "ncbi_protein" : "ncbi_nuccore",
        page_url: url,
        action: "open_new",
        payload
      };
    }
  });
})();
