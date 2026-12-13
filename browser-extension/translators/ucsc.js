globalThis.PyBioEditTranslators = globalThis.PyBioEditTranslators || [];

globalThis.PyBioEditTranslators.push({
  id: "ucsc",
  label: "UCSC Genome Browser",
  badge: "UCSC",
  matches: (url) => /^https:\/\/genome\.ucsc\.edu\/cgi-bin\/(hgTracks|hgBlat)/i.test(url),

  detect: (doc, url) => {
    const params = new URL(url).searchParams;
    const db = params.get("db") || doc.querySelector("input[name='db']")?.value || "";
    const posRaw =
      params.get("position") ||
      doc.querySelector("input[name='position']")?.value ||
      doc.querySelector("#positionInput")?.value ||
      "";
    const canExtract = /hgTracks/i.test(url);
    const shortPos = posRaw ? `${db ? db + " " : ""}${posRaw}` : db;
    return {
      canInject: Boolean(doc.querySelector("textarea[name='userSeq']")),
      supportsMultiple: true,
      injectMolecule: "any",
      canExtract,
      extractLabel: shortPos ? `Import UCSC (${shortPos})` : "Import UCSC Region"
    };
  },

  inject: (doc, selection, mode = "replace") => {
    const box = doc.querySelector("textarea[name='userSeq']");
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
    const db = params.get("db") || doc.querySelector("input[name='db']")?.value || null;
    const hgsid = params.get("hgsid") || doc.querySelector("input[name='hgsid']")?.value || null;
    const posRaw =
      params.get("position") ||
      doc.querySelector("input[name='position']")?.value ||
      doc.querySelector("#positionInput")?.value ||
      "";
    const match = posRaw.replace(/,/g, "").match(/^([^:]+):(\d+)-(\d+)$/);

    const ignoredTracks = new Set(["ruler", "cytoBandIdeo", "cytoBand"]);
    const excludedPattern = /^(phastCons|phyloP|multiz|cons\d+way|gc5Base|wig|bigWig)|(?:Wig|BigWig)$/i;
    const visibleTracks = [];
    for (const row of doc.querySelectorAll("tr[id^='tr_']")) {
      const id = row.id.slice(3).trim();
      if (!id || ignoredTracks.has(id) || excludedPattern.test(id) || visibleTracks.includes(id)) {
        continue;
      }
      visibleTracks.push(id);
    }

    return {
      source: "ucsc",
      page_url: url,
      action: "open_new",
      payload: {
        db,
        hgsid,
        chrom: match ? match[1] : null,
        start: match ? Number(match[2]) : null,
        end: match ? Number(match[3]) : null,
        visible_tracks: visibleTracks
      }
    };
  }
});
