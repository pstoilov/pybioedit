const statusEl = document.getElementById("status");
const statusTextEl = document.getElementById("status-text");
const btnRetry = document.getElementById("btn-retry");
const siteEl = document.getElementById("site");
const pullCard = document.getElementById("pull-card");
const importCard = document.getElementById("import-card");
const docSelect = document.getElementById("doc-select");
const selPreviewEl = document.getElementById("sel-preview");
const molWarningEl = document.getElementById("mol-warning");
const btnInject = document.getElementById("btn-inject");
const btnAppend = document.getElementById("btn-append");
const btnExtract = document.getElementById("btn-extract");
const logEl = document.getElementById("log");

let activeTabId = null;
let detectedSite = null;
let currentSelectionData = null;

function setLog(msg, kind = "") {
  logEl.textContent = msg;
  logEl.className = kind ? `log ${kind}` : "log";
}

function updateSelectionPreview() {
  const data = currentSelectionData;
  const selected = data?.selected?.length
    ? data.selected
    : (data?.active ? [data.active] : []);

  if (selected.length === 0) {
    selPreviewEl.textContent = "No sequence open in PyBioEdit.";
    molWarningEl.classList.add("hidden");
    btnInject.disabled = true;
    btnAppend.disabled = true;
    return;
  }

  if (selected.length > 1) {
    const totalLen = selected.reduce((sum, s) => sum + (s.sequence?.length || 0), 0);
    selPreviewEl.textContent = `${selected.length} sequences selected (${totalLen.toLocaleString()} residues total, multi-FASTA)`;
  } else {
    const item = selected[0];
    const unit = item.molecule === "protein" ? "aa" : "bp";
    const rangeTag = item.is_subselection && item.range
      ? ` • subselection ${item.range.start}-${item.range.end}`
      : "";
    selPreviewEl.textContent = `${item.name} • ${(item.sequence?.length || 0).toLocaleString()} ${unit} • ${(item.molecule || "dna").toUpperCase()}${rangeTag}`;
  }

  // Molecule mismatch hint
  const expectedMol = detectedSite?.injectMolecule || "any";
  const actualMol = selected[0]?.molecule || "dna";
  if (expectedMol !== "any" && actualMol !== expectedMol) {
    molWarningEl.textContent = `Heads up: this page expects ${expectedMol.toUpperCase()}, but the selected sequence is ${actualMol.toUpperCase()}.`;
    molWarningEl.classList.remove("hidden");
  } else {
    molWarningEl.classList.add("hidden");
  }

  btnInject.disabled = !detectedSite?.canInject;
  btnAppend.disabled = !(detectedSite?.canInject && detectedSite?.supportsMultiple);
}

async function refreshSelection(docId = "") {
  const sel = await chrome.runtime.sendMessage({
    type: "GET_SELECTION",
    docId: docId || undefined
  });
  if (!sel?.ok) {
    selPreviewEl.textContent = sel?.error || "Could not read PyBioEdit selection.";
    btnInject.disabled = true;
    return;
  }
  currentSelectionData = sel.data;

  // Populate document picker on initial load
  if (!docId && docSelect.options.length === 0) {
    const optCur = document.createElement("option");
    optCur.value = "";
    optCur.textContent = "Current PyBioEdit Selection";
    docSelect.appendChild(optCur);

    for (const doc of sel.data.open_documents || []) {
      const opt = document.createElement("option");
      opt.value = doc.id;
      const unit = doc.molecule === "protein" ? "aa" : "bp";
      opt.textContent = `${doc.name} (${doc.length} ${unit})`;
      docSelect.appendChild(opt);
    }
  }

  updateSelectionPreview();
}

async function init() {
  setLog("");
  btnRetry.classList.add("hidden");
  pullCard.classList.add("hidden");
  importCard.classList.add("hidden");
  docSelect.innerHTML = "";
  statusEl.className = "status";
  statusTextEl.textContent = "Checking PyBioEdit...";

  const health = await chrome.runtime.sendMessage({ type: "HEALTH" });
  if (!health?.ok) {
    statusEl.className = "status err";
    statusTextEl.textContent = "PyBioEdit not running";
    btnRetry.classList.remove("hidden");
    siteEl.textContent = "Launch PyBioEdit to connect.";
    return;
  }

  statusEl.className = "status ok";
  statusTextEl.textContent = `Connected (v${health.data.version})`;

  const [tab] = await chrome.tabs.query({ active: true, currentWindow: true });
  if (!tab?.id) return;
  activeTabId = tab.id;

  try {
    const detected = await chrome.tabs.sendMessage(activeTabId, { type: "DETECT" });
    if (!detected?.supported) {
      siteEl.textContent = "No translator for this page.";
      return;
    }
    detectedSite = detected;
    siteEl.textContent = detected.label;

    if (detected.canInject) {
      pullCard.classList.remove("hidden");
      if (detected.supportsMultiple) {
        btnInject.textContent = "Replace";
        btnAppend.classList.remove("hidden");
      } else {
        btnInject.textContent = "Pull Sequence(s) from PyBioEdit";
        btnAppend.classList.add("hidden");
      }
      await refreshSelection();
    }
    if (detected.canExtract) {
      importCard.classList.remove("hidden");
      btnExtract.textContent = detected.extractLabel || "Import Page Data";
      btnExtract.disabled = false;
    }
    if (!detected.canInject && !detected.canExtract) {
      setLog("Open a sequence record, BLAST form/result, or genome region on this site.");
    }
  } catch {
    siteEl.textContent = "Unsupported page (try refreshing tab).";
  }
}

btnRetry.addEventListener("click", () => init());

docSelect.addEventListener("change", async () => {
  await refreshSelection(docSelect.value);
});

async function doInject(mode) {
  btnInject.disabled = true;
  btnAppend.disabled = true;
  setLog(mode === "append" ? "Appending sequence(s) to page..." : "Sending sequence(s) to page...");
  try {
    await refreshSelection(docSelect.value);
    const data = currentSelectionData;
    const selected = data?.selected?.length
      ? data.selected
      : (data?.active ? [data.active] : []);
    if (selected.length === 0) {
      setLog("No active sequence in PyBioEdit.", "err");
      return;
    }
    const res = await chrome.tabs.sendMessage(activeTabId, {
      type: "INJECT",
      mode,
      active: data.active,
      selection: data
    });
    if (res?.ok) {
      const verb = mode === "append" ? "Appended" : "Inserted";
      setLog(
        selected.length > 1
          ? `${verb} ${selected.length} sequences.`
          : `${verb} ${selected[0].name}.`,
        "ok"
      );
    } else {
      setLog(res?.error || "Inject failed.", "err");
    }
  } finally {
    btnInject.disabled = !detectedSite?.canInject;
    btnAppend.disabled = !(detectedSite?.canInject && detectedSite?.supportsMultiple);
  }
}

btnInject.addEventListener("click", () => doInject("replace"));
btnAppend.addEventListener("click", () => doInject("append"));

btnExtract.addEventListener("click", async () => {
  const origLabel = btnExtract.textContent;
  btnExtract.disabled = true;
  btnExtract.textContent = "Extracting page data...";
  setLog("Reading page...");
  try {
    const extracted = await chrome.tabs.sendMessage(activeTabId, { type: "EXTRACT" });
    if (!extracted?.ok) {
      setLog(extracted?.error || "Could not read page data.", "err");
      return;
    }
    btnExtract.textContent = "Sending to PyBioEdit...";
    const res = await chrome.runtime.sendMessage({ type: "IMPORT", payload: extracted.data });
    if (res?.ok) {
      setLog(res.data.message || "Queued import in PyBioEdit.", "ok");
    } else {
      setLog(res?.error || "Import failed.", "err");
    }
  } finally {
    btnExtract.textContent = origLabel;
    btnExtract.disabled = false;
  }
});

init();
