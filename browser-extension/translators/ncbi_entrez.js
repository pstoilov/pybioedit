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

    const checked = doc.querySelectorAll("input[type='checkbox'][name$='.uid']:checked");
    for (const cb of checked) {
      add(cb.value);
    }
    if (ids.length > 0) return ids;

    const parsed = new URL(url);
    const pathMatch = parsed.pathname.match(/^\/(?:nuccore|nucleotide|protein)\/([A-Za-z0-9_.]+)\/?$/i);
    if (pathMatch && !["advanced", "limits", "term"].includes(pathMatch[1].toLowerCase())) {
      add(pathMatch[1]);
    }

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
    badge: "NCBI",
    matches: (url) =>
      /^https:\/\/(?:www\.)?ncbi\.nlm\.nih\.gov\/(nuccore|nucleotide|protein)(?:\/|$|\?)/i.test(url),

    detect: (doc, url) => {
      const ids = extractIds(doc, url);
      const db = detectDb(url);
      const kind = db === "protein" ? "Protein" : "Nucleotide";
      let extractLabel = `Import NCBI ${kind}`;
      if (ids.length === 1) extractLabel = `Import NCBI ${ids[0]}`;
      else if (ids.length > 1) extractLabel = `Import ${ids.length} Checked NCBI Records`;
      return {
        canInject: false,
        injectMolecule: "any",
        canExtract: ids.length > 0,
        extractLabel
      };
    },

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
