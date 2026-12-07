globalThis.PyBioEditTranslators = globalThis.PyBioEditTranslators || [];

globalThis.PyBioEditTranslators.push({
  id: "ucsc",
  label: "UCSC Genome Browser",
  matches: (url) => /^https:\/\/genome\.ucsc\.edu\/cgi-bin\/(hgTracks|hgBlat)/i.test(url),

  detect: (doc, url) => ({
    canInject: Boolean(doc.querySelector("textarea[name='userSeq']")),
    canExtract: /hgTracks/i.test(url)
  }),

  inject: (doc, active) => {
    const box = doc.querySelector("textarea[name='userSeq']");
    if (!box) return false;
    box.value = active.fasta || active.sequence;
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

    return {
      source: "ucsc",
      page_url: url,
      action: "open_new",
      payload: {
        db,
        hgsid,
        chrom: match ? match[1] : null,
        start: match ? Number(match[2]) : null,
        end: match ? Number(match[3]) : null
      }
    };
  }
});
