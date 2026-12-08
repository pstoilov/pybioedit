globalThis.PyBioEditTranslators = globalThis.PyBioEditTranslators || [];

(function () {
  const GENOME_TO_SPECIES = {
    grch38: "homo_sapiens",
    grch37: "homo_sapiens",
    "t2t-chm13": "homo_sapiens",
    grcm39: "mus_musculus",
    grcm38: "mus_musculus",
    grcz11: "danio_rerio",
    mratbn72: "rattus_norvegicus",
    bdgp6: "drosophila_melanogaster",
    wbcel235: "caenorhabditis_elegans",
    r64: "saccharomyces_cerevisiae",
    "gca_000001405.29": "homo_sapiens",
    "gca_000001405.28": "homo_sapiens",
    "gca_000001405.14": "homo_sapiens",
    "gca_009914755.4": "homo_sapiens",
    "gca_000001635.9": "mus_musculus",
    "gca_000002035.4": "danio_rerio"
  };

  function inferSeqTypeFromId(eid, fallback = "genomic") {
    if (/^ENS[A-Z]*P\d+/i.test(eid)) return "protein";
    if (/^ENS[A-Z]*T\d+/i.test(eid)) return "cdna";
    if (/^ENS[A-Z]*G\d+/i.test(eid)) return "genomic";
    return fallback;
  }

  function resolveSpecies(genomeOrSpecies) {
    const raw = (genomeOrSpecies || "").trim();
    if (!raw) return "homo_sapiens";
    const low = raw.toLowerCase();
    if (GENOME_TO_SPECIES[low]) return GENOME_TO_SPECIES[low];
    return raw;
  }

  function parseEntityToken(token, species, restBase) {
    const clean = decodeURIComponent(token || "").trim();
    if (!clean) return null;

    // New Ensembl entity tokens: gene:ENSG..., transcript:ENST..., protein:ENSP..., location:17:100-200
    const m = clean.match(/^(gene|transcript|protein|location):(.+)$/i);
    if (!m) return null;
    const kind = m[1].toLowerCase();
    const val = m[2].trim();

    if (kind === "location") {
      // Strip optional trailing strand or extra colon segments if present (e.g. 17:7668402-7687550)
      const locMatch = val.match(/^([^:]+):([\d,]+)(?:-|\.\.)([\d,]+)/);
      if (locMatch) {
        const region = `${locMatch[1]}:${locMatch[2].replace(/,/g, "")}-${locMatch[3].replace(/,/g, "")}`;
        return { kind: "region", species, region, ensembl_id: "", seq_type: "genomic", rest_base: restBase };
      }
      return null;
    }

    const seqType = kind === "protein" ? "protein" : (kind === "transcript" ? "cdna" : "genomic");
    // Strip version suffix if present for REST lookup compatibility only when needed; Ensembl REST accepts unversioned IDs
    const cleanId = val.split(".")[0];
    return { kind, species, ensembl_id: cleanId, region: "", seq_type: seqType, rest_base: restBase };
  }

  function parseNewEnsemblUrl(parsed, restBase) {
    const pathParts = parsed.pathname.split("/").filter(Boolean);
    const app = (pathParts[0] || "").toLowerCase();
    const params = parsed.searchParams;

    if (app === "entity-viewer" || app === "genome-browser" || app === "sequence-viewer") {
      const genomeSeg = pathParts[1] || "";
      const species = resolveSpecies(genomeSeg);
      const effectiveRest = genomeSeg.toLowerCase() === "grch37"
        ? "https://grch37.rest.ensembl.org"
        : restBase;

      // 1. Check path segments after app/genome for gene:..., transcript:..., protein:..., location:...
      for (let i = 2; i < pathParts.length; i++) {
        const parsedTok = parseEntityToken(pathParts[i], species, effectiveRest);
        if (parsedTok) {
          // If on ?view=protein or ?transcript_id=...
          const view = (params.get("view") || "").toLowerCase();
          if (view === "protein" && parsedTok.kind === "transcript") {
            parsedTok.seq_type = "protein";
          }
          return parsedTok;
        }
      }

      // 2. Check query params used by new Genome Browser / Entity Viewer (?focus=gene:..., ?location=...)
      for (const key of ["focus", "entity", "location"]) {
        const qVal = params.get(key);
        if (!qVal) continue;
        const parsedTok = parseEntityToken(qVal, species, effectiveRest);
        if (parsedTok) return parsedTok;
        // Plain chrom:start-end in ?location=
        if (key === "location") {
          const locMatch = qVal.match(/^([^:]+):([\d,]+)(?:-|\.\.)([\d,]+)/);
          if (locMatch) {
            const region = `${locMatch[1]}:${locMatch[2].replace(/,/g, "")}-${locMatch[3].replace(/,/g, "")}`;
            return { kind: "region", species, region, ensembl_id: "", seq_type: "genomic", rest_base: effectiveRest };
          }
        }
      }
    }

    return null;
  }

  function parseLegacyEnsemblUrl(parsed, restBase) {
    const params = parsed.searchParams;
    const pathParts = parsed.pathname.split("/").filter(Boolean);
    const firstSeg = pathParts[0] || "";
    const nonSpecies = new Set([
      "Multi", "Tools", "info", "Help", "index.html", "id",
      "blast", "entity-viewer", "genome-browser", "sequence-viewer", "species-selector"
    ]);
    const species = firstSeg && !nonSpecies.has(firstSeg) ? firstSeg : "homo_sapiens";
    const section = (pathParts[1] || "").toLowerCase();

    const pId = (params.get("p") || "").trim();
    const tId = (params.get("t") || "").trim();
    const gId = (params.get("g") || "").trim();
    const regionRaw = (params.get("r") || "").trim();

    if (section === "location" && regionRaw) {
      return { kind: "region", species, region: regionRaw, ensembl_id: "", seq_type: "genomic", rest_base: restBase };
    }
    if (section === "transcript" && (pId || tId)) {
      if (pId && /protein/i.test(parsed.pathname)) {
        return { kind: "protein", species, ensembl_id: pId, region: "", seq_type: "protein", rest_base: restBase };
      }
      return { kind: "transcript", species, ensembl_id: tId || pId, region: "", seq_type: tId ? "cdna" : "protein", rest_base: restBase };
    }
    if (pId && /protein/i.test(parsed.pathname)) {
      return { kind: "protein", species, ensembl_id: pId, region: "", seq_type: "protein", rest_base: restBase };
    }
    if (gId) {
      return { kind: "gene", species, ensembl_id: gId, region: "", seq_type: "genomic", rest_base: restBase };
    }
    if (tId) {
      return { kind: "transcript", species, ensembl_id: tId, region: "", seq_type: "cdna", rest_base: restBase };
    }
    if (regionRaw) {
      return { kind: "region", species, region: regionRaw, ensembl_id: "", seq_type: "genomic", rest_base: restBase };
    }
    const idMatch = parsed.pathname.match(/\/id\/([A-Za-z0-9_.]+)/i);
    if (idMatch) {
      const eid = idMatch[1].split(".")[0];
      const seqType = inferSeqTypeFromId(eid, "genomic");
      return { kind: seqType, species, ensembl_id: eid, region: "", seq_type: seqType, rest_base: restBase };
    }
    return null;
  }

  function parseEnsemblPage(doc, url) {
    const parsed = new URL(url);
    const host = parsed.hostname.toLowerCase();
    const restBase = host.startsWith("grch37.")
      ? "https://grch37.rest.ensembl.org"
      : "https://rest.ensembl.org";

    const fromNew = parseNewEnsemblUrl(parsed, restBase);
    if (fromNew) return fromNew;

    const fromLegacy = parseLegacyEnsemblUrl(parsed, restBase);
    if (fromLegacy) return fromLegacy;

    // Fallback: scan URL or heading for an Ensembl stable ID (ENSG/ENST/ENSP) on entity pages
    if (/\/(entity-viewer|genome-browser|sequence-viewer)/i.test(parsed.pathname)) {
      const idInUrl = parsed.href.match(/\b(ENS[A-Z]*[GTP]\d+)(?:\.\d+)?\b/i);
      if (idInUrl) {
        const eid = idInUrl[1].toUpperCase();
        const seqType = inferSeqTypeFromId(eid, "genomic");
        return { kind: seqType, species: "homo_sapiens", ensembl_id: eid, region: "", seq_type: seqType, rest_base: restBase };
      }
      const h1Text = doc?.querySelector("h1")?.textContent || "";
      const idInDom = h1Text.match(/\b(ENS[A-Z]*[GTP]\d+)(?:\.\d+)?\b/i);
      if (idInDom) {
        const eid = idInDom[1].toUpperCase();
        const seqType = inferSeqTypeFromId(eid, "genomic");
        return { kind: seqType, species: "homo_sapiens", ensembl_id: eid, region: "", seq_type: seqType, rest_base: restBase };
      }
    }

    return null;
  }

  function findBlastTextarea(doc, url) {
    // Legacy Ensembl BLAST selectors
    const legacy =
      doc.querySelector("textarea[name='query_sequence']") ||
      doc.querySelector("#query_sequence") ||
      doc.querySelector("textarea.query_sequence");
    if (legacy) return legacy;

    // New Ensembl SPA BLAST page (/blast)
    const isBlastPage = /\/blast(?:\/|$|\?)/i.test(new URL(url).pathname);
    if (!isBlastPage) return null;

    const specific =
      doc.querySelector("textarea[placeholder*='FASTA' i]") ||
      doc.querySelector("textarea[placeholder*='sequence' i]") ||
      doc.querySelector("textarea[aria-label*='sequence' i]") ||
      doc.querySelector("main textarea");
    if (specific) return specific;

    // Last resort on /blast: first visible textarea
    for (const ta of doc.querySelectorAll("textarea")) {
      if (ta.offsetParent !== null) return ta;
    }
    return doc.querySelector("textarea");
  }

  globalThis.PyBioEditTranslators.push({
    id: "ensembl",
    label: "Ensembl",
    badge: "ENS",
    matches: (url) => /^https:\/\/(?:[a-z0-9-]+\.)?ensembl\.org\//i.test(url),

    detect: (doc, url) => {
      const info = parseEnsemblPage(doc, url);
      const canInject = Boolean(findBlastTextarea(doc, url));
      let extractLabel = "Import from Ensembl";
      if (info?.ensembl_id) {
        extractLabel = `Import Ensembl ${info.ensembl_id}`;
      } else if (info?.region) {
        extractLabel = `Import Ensembl (${info.region})`;
      }
      return {
        canInject,
        injectMolecule: "any",
        canExtract: Boolean(info),
        extractLabel
      };
    },

    inject: (doc, selection) => {
      const box = findBlastTextarea(doc, window.location.href);
      if (!box) return false;
      const val = selection.fasta || selection.active?.fasta || selection.sequence || "";
      // React-friendly value setter so the new Ensembl SPA detects the input change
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
      const info = parseEnsemblPage(doc, url) || {};
      return {
        source: "ensembl",
        page_url: url,
        action: "open_new",
        payload: {
          ensembl_id: info.ensembl_id || "",
          species: info.species || "homo_sapiens",
          region: info.region || "",
          seq_type: info.seq_type || "",
          rest_base: info.rest_base || "https://rest.ensembl.org"
        }
      };
    }
  });
})();
