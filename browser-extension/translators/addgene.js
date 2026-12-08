globalThis.PyBioEditTranslators = globalThis.PyBioEditTranslators || [];

(function () {
  function extractPlasmidId(url) {
    const match = new URL(url).pathname.match(/^\/(\d+)(?:\/|$)/);
    return match ? match[1] : null;
  }

  function extractPlasmidName(doc, plasmidId) {
    const heading =
      doc.querySelector(".material-name") ||
      doc.querySelector("h1 span") ||
      doc.querySelector("h1");
    const raw = (heading?.textContent || "").trim().replace(/\s+/g, " ");
    if (raw) return raw;
    const title = (doc.title || "").replace(/^Addgene:\s*/i, "").trim();
    return title || (plasmidId ? `Addgene_${plasmidId}` : "Addgene_Plasmid");
  }

  function scanLinks(rootDoc, baseUrl) {
    const gbkUrls = [];
    const dnaUrls = [];
    const fastaUrls = [];
    const anchors = rootDoc.querySelectorAll("a[href]");
    for (const a of anchors) {
      const rawHref = (a.getAttribute("href") || "").trim();
      if (!rawHref || rawHref.startsWith("#") || /^javascript:/i.test(rawHref)) continue;
      let absUrl;
      try {
        absUrl = new URL(rawHref, baseUrl).href;
      } catch {
        continue;
      }
      const cleanPath = absUrl.split("?")[0].split("#")[0].toLowerCase();
      const text = (a.textContent || "").trim().toLowerCase();
      const dlAttr = (a.getAttribute("download") || "").toLowerCase();

      if (
        /\.(gbk|gb|genbank)$/.test(cleanPath) ||
        /\.(gbk|gb|genbank)$/.test(dlAttr) ||
        a.classList.contains("genbank-file-download") ||
        (text === "genbank" && /addgene\.org/i.test(absUrl))
      ) {
        if (!gbkUrls.includes(absUrl)) gbkUrls.push(absUrl);
      } else if (
        /\.dna$/.test(cleanPath) ||
        /\.dna$/.test(dlAttr) ||
        a.classList.contains("snapgene-file-download") ||
        (text === "snapgene" && /addgene\.org/i.test(absUrl))
      ) {
        if (!dnaUrls.includes(absUrl)) dnaUrls.push(absUrl);
      } else if (
        /\.(fasta|fa|fna)$/.test(cleanPath) ||
        /\.(fasta|fa|fna)$/.test(dlAttr) ||
        (text === "fasta" && /addgene\.org/i.test(absUrl))
      ) {
        if (!fastaUrls.includes(absUrl)) fastaUrls.push(absUrl);
      }
    }
    return { gbkUrls, dnaUrls, fastaUrls };
  }

  function extractInlineSequence(rootDoc) {
    for (const el of rootDoc.querySelectorAll("textarea, pre, code")) {
      const txt = (el.value ?? el.textContent ?? "").trim();
      if (!txt || txt.length < 40) continue;
      if (/^LOCUS\s+/m.test(txt) && /\nORIGIN\b/m.test(txt)) {
        return { genbank_text: txt, fasta_text: "" };
      }
      if (/^>\S+/m.test(txt) && /[ACGTNacgtn]{30,}/.test(txt)) {
        return { genbank_text: "", fasta_text: txt };
      }
    }
    return { genbank_text: "", fasta_text: "" };
  }

  async function fetchViaBackground(url, asBase64 = false) {
    try {
      const res = await chrome.runtime.sendMessage({
        type: "FETCH_REMOTE",
        url,
        asBase64
      });
      if (res?.ok) return res;
    } catch {
      // Ignore and let caller try next candidate
    }
    return null;
  }

  globalThis.PyBioEditTranslators.push({
    id: "addgene",
    label: "Addgene Plasmid",
    badge: "ADDG",
    matches: (url) => /^https:\/\/(?:www\.)?addgene\.org\/\d+(?:\/|$)/i.test(url),

    detect: (doc, url) => {
      const pid = extractPlasmidId(url);
      const name = pid ? extractPlasmidName(doc, pid) : "";
      const shortName = name && name.length <= 24 ? `${name} (#${pid})` : `#${pid}`;
      return {
        canInject: false,
        injectMolecule: "any",
        canExtract: Boolean(pid),
        extractLabel: pid ? `Import Addgene ${shortName}` : "Import Addgene Plasmid"
      };
    },

    inject: () => false,

    extract: async (doc, url) => {
      const plasmidId = extractPlasmidId(url);
      const name = extractPlasmidName(doc, plasmidId);
      const sequencesPageUrl = plasmidId
        ? `https://www.addgene.org/${plasmidId}/sequences/`
        : url;

      let { gbkUrls, dnaUrls, fastaUrls } = scanLinks(doc, url);
      let inlineSeq = extractInlineSequence(doc);

      if (
        gbkUrls.length === 0 &&
        dnaUrls.length === 0 &&
        fastaUrls.length === 0 &&
        !inlineSeq.genbank_text &&
        plasmidId &&
        !/\/sequences\/?/i.test(url)
      ) {
        const seqPage = await fetchViaBackground(sequencesPageUrl, false);
        if (seqPage?.text) {
          const parsedDoc = new DOMParser().parseFromString(seqPage.text, "text/html");
          const discovered = scanLinks(parsedDoc, sequencesPageUrl);
          gbkUrls = discovered.gbkUrls;
          dnaUrls = discovered.dnaUrls;
          fastaUrls = discovered.fastaUrls;
          if (!inlineSeq.genbank_text && !inlineSeq.fasta_text) {
            inlineSeq = extractInlineSequence(parsedDoc);
          }
        }
      }

      let genbankText = inlineSeq.genbank_text || "";
      let snapgeneB64 = "";
      let fastaText = inlineSeq.fasta_text || "";

      if (!genbankText) {
        for (const u of gbkUrls) {
          const res = await fetchViaBackground(u, false);
          if (res?.text && /LOCUS\s+/i.test(res.text)) {
            genbankText = res.text;
            break;
          }
        }
      }

      if (!genbankText) {
        for (const u of dnaUrls) {
          const res = await fetchViaBackground(u, true);
          if (res?.base64) {
            snapgeneB64 = res.base64;
            break;
          }
        }
      }

      if (!genbankText && !snapgeneB64 && !fastaText) {
        for (const u of fastaUrls) {
          const res = await fetchViaBackground(u, false);
          if (res?.text && res.text.trim().length > 10) {
            fastaText = res.text;
            break;
          }
        }
      }

      return {
        source: "addgene",
        page_url: url,
        action: "open_new",
        payload: {
          plasmid_id: plasmidId,
          name,
          genbank_text: genbankText,
          snapgene_b64: snapgeneB64,
          fasta_text: fastaText,
          genbank_url: gbkUrls[0] || "",
          snapgene_url: dnaUrls[0] || "",
          sequences_page_url: sequencesPageUrl
        }
      };
    }
  });
})();
