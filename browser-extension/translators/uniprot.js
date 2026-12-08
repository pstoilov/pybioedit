globalThis.PyBioEditTranslators = globalThis.PyBioEditTranslators || [];

(function () {
  const ACCESSION_RE = /^[A-NR-Z][0-9][A-Z0-9]{3}[0-9](?:-\d+)?$|^[OPQ][0-9][A-Z0-9]{3}[0-9](?:-\d+)?$|^A0A[A-Z0-9]{7}(?:-\d+)?$/i;

  function extractAccessions(doc, url) {
    const accs = [];
    const add = (val) => {
      const clean = (val || "").trim().toUpperCase();
      if (clean && ACCESSION_RE.test(clean) && !accs.includes(clean)) {
        accs.push(clean);
      }
    };

    // 1. Checked rows on UniProtKB search results table
    const checked = doc.querySelectorAll("input[type='checkbox']:checked");
    for (const cb of checked) {
      const row = cb.closest("tr, li, article");
      if (!row) continue;
      for (const a of row.querySelectorAll("a[href*='/uniprotkb/']")) {
        const m = (a.getAttribute("href") || "").match(/\/uniprotkb\/([A-Za-z0-9-]+)(?:\/|$|\?)/i);
        if (m) add(m[1]);
      }
    }
    if (accs.length > 0) return accs;

    // 2. Single-entry URL: /uniprotkb/P04637/entry or /uniprotkb/P04637
    const parsed = new URL(url);
    const m = parsed.pathname.match(/^\/uniprotkb\/([A-Za-z0-9-]+)(?:\/|$)/i);
    if (m) add(m[1]);

    return accs;
  }

  function findSequenceTextarea(doc, url) {
    if (!/^https:\/\/(?:www\.)?uniprot\.org\/(blast|align)/i.test(url)) return null;
    return (
      doc.querySelector("textarea[name='sequence']") ||
      doc.querySelector("textarea[placeholder*='FASTA' i]") ||
      doc.querySelector("textarea[placeholder*='sequence' i]") ||
      doc.querySelector("main textarea")
    );
  }

  globalThis.PyBioEditTranslators.push({
    id: "uniprot",
    label: "UniProtKB",
    badge: "UNIP",
    matches: (url) => /^https:\/\/(?:www\.)?uniprot\.org\//i.test(url),

    detect: (doc, url) => {
      const accs = extractAccessions(doc, url);
      const canInject = Boolean(findSequenceTextarea(doc, url));
      let extractLabel = "Import UniProt Entry";
      if (accs.length === 1) extractLabel = `Import UniProt ${accs[0]}`;
      else if (accs.length > 1) extractLabel = `Import ${accs.length} UniProt Entries`;
      return {
        canInject,
        injectMolecule: "protein",
        canExtract: accs.length > 0,
        extractLabel
      };
    },

    inject: (doc, selection) => {
      const box = findSequenceTextarea(doc, window.location.href);
      if (!box) return false;
      const val = selection.fasta || selection.active?.fasta || selection.sequence || "";
      // React-friendly value setter so UniProt's SPA detects the input change
      const proto = Object.getOwnPropertyDescriptor(window.HTMLTextAreaElement.prototype, "value");
      if (proto?.set) {
        proto.set.call(box, val);
      } else {
        box.value = val;
      }
      box.dispatchEvent(new Event("input", { bubbles: true }));
      box.dispatchEvent(new Event("change", { bubbles: true }));
      return true;
    },

    extract: (doc, url) => {
      const accessions = extractAccessions(doc, url);
      return {
        source: "uniprot",
        page_url: url,
        action: "open_new",
        payload: { accessions }
      };
    }
  });
})();
