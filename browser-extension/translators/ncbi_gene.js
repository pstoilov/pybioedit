globalThis.PyBioEditTranslators = globalThis.PyBioEditTranslators || [];

(function () {
  function extractGeneIds(doc, url) {
    const ids = [];
    const add = (val) => {
      const clean = (val || "").trim();
      if (/^\d+$/.test(clean) && !ids.includes(clean)) {
        ids.push(clean);
      }
    };

    // 1. Checked rows on NCBI Gene search results (?term=...)
    const checkedUidBoxes = doc.querySelectorAll("input[type='checkbox'][name$='.uid']:checked");
    for (const cb of checkedUidBoxes) {
      add(cb.value);
    }
    if (ids.length > 0) return ids;

    // Fallback for alternative checkbox layouts on search tables
    const anyChecked = doc.querySelectorAll("table input[type='checkbox']:checked, .rslt input[type='checkbox']:checked");
    for (const cb of anyChecked) {
      add(cb.value);
      const row = cb.closest("tr, .rslt, li");
      if (row) {
        for (const a of row.querySelectorAll("a[href*='/gene/']")) {
          const m = (a.getAttribute("href") || "").match(/\/gene\/(\d+)(?:\/|$|\?)/i);
          if (m) add(m[1]);
        }
      }
    }
    if (ids.length > 0) return ids;

    // 2. Single Gene record URL: /gene/6606
    const parsed = new URL(url);
    const pathMatch = parsed.pathname.match(/^\/gene\/(\d+)(?:\/|$)/i);
    if (pathMatch) {
      add(pathMatch[1]);
      return ids;
    }

    // 3. Single Gene page fallback via meta tag (avoid auto-selecting all results on ?term= search pages)
    if (!parsed.searchParams.has("term")) {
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
    id: "ncbi_gene",
    label: "NCBI Gene",
    badge: "GENE",
    matches: (url) => /^https:\/\/(?:www\.)?ncbi\.nlm\.nih\.gov\/gene(?:\/|$|\?)/i.test(url),

    detect: (doc, url) => {
      const ids = extractGeneIds(doc, url);
      let extractLabel = "Import NCBI Gene";
      if (ids.length === 1) {
        extractLabel = `Import NCBI Gene #${ids[0]}`;
      } else if (ids.length > 1) {
        extractLabel = `Import ${ids.length} Checked NCBI Genes`;
      }
      return {
        canInject: false,
        injectMolecule: "any",
        canExtract: ids.length > 0,
        extractLabel
      };
    },

    inject: () => false,

    extract: (doc, url) => {
      const gene_ids = extractGeneIds(doc, url);
      return {
        source: "ncbi_gene",
        page_url: url,
        action: "open_new",
        payload: {
          gene_ids,
          link_mode: "refseq_rna"
        }
      };
    }
  });
})();
