const statusEl = document.getElementById("status");
const siteEl = document.getElementById("site");
const btnInject = document.getElementById("btn-inject");
const btnExtract = document.getElementById("btn-extract");
const logEl = document.getElementById("log");

let activeTabId = null;

async function init() {
  const health = await chrome.runtime.sendMessage({ type: "HEALTH" });
  if (!health?.ok) {
    statusEl.textContent = "PyBioEdit not running";
    statusEl.className = "err";
    return;
  }
  statusEl.textContent = `Connected (PyBioEdit ${health.data.version})`;
  statusEl.className = "ok";

  const [tab] = await chrome.tabs.query({ active: true, currentWindow: true });
  if (!tab?.id) return;
  activeTabId = tab.id;

  try {
    const detected = await chrome.tabs.sendMessage(activeTabId, { type: "DETECT" });
    if (!detected?.supported) {
      siteEl.textContent = "No translator for this page.";
      return;
    }
    siteEl.textContent = `Site: ${detected.label}`;
    btnInject.disabled = !detected.canInject;
    btnExtract.disabled = !detected.canExtract;
  } catch {
    siteEl.textContent = "Unsupported page.";
  }
}

btnInject.addEventListener("click", async () => {
  const sel = await chrome.runtime.sendMessage({ type: "GET_SELECTION" });
  const selected = sel?.data?.selected?.length
    ? sel.data.selected
    : (sel?.data?.active ? [sel.data.active] : []);
  if (!sel?.ok || selected.length === 0) {
    logEl.textContent = sel?.error || "No active sequence in PyBioEdit.";
    return;
  }
  const res = await chrome.tabs.sendMessage(activeTabId, {
    type: "INJECT",
    active: sel.data.active,
    selection: sel.data
  });
  if (res?.ok) {
    logEl.textContent =
      selected.length > 1
        ? `Inserted ${selected.length} sequences.`
        : `Inserted ${selected[0].name}.`;
  } else {
    logEl.textContent = res?.error || "Inject failed.";
  }
});

btnExtract.addEventListener("click", async () => {
  const extracted = await chrome.tabs.sendMessage(activeTabId, { type: "EXTRACT" });
  if (!extracted?.ok) {
    logEl.textContent = "Could not read page data.";
    return;
  }
  const res = await chrome.runtime.sendMessage({ type: "IMPORT", payload: extracted.data });
  logEl.textContent = res?.ok ? res.data.message : (res?.error || "Import failed.");
});

init();
