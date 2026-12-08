const BASE_URL = "http://127.0.0.1:27182";
const ALLOWED_FETCH_REMOTE_RE = /^https:\/\/(?:[a-z0-9-]+\.)?addgene\.org\//i;
const COMMON_HEADERS = {
  "X-PyBioEdit-Connector": "1",
  "Content-Type": "application/json"
};

async function apiRequest(path, options = {}) {
  const response = await fetch(`${BASE_URL}${path}`, {
    ...options,
    headers: { ...COMMON_HEADERS, ...(options.headers || {}) }
  });
  const data = await response.json().catch(() => ({}));
  if (!response.ok) {
    throw new Error(data.error || `HTTP ${response.status}`);
  }
  return data;
}

function updateTabBadge(tabId, msg) {
  if (!tabId) return;
  if (msg.supported && (msg.canInject || msg.canExtract)) {
    chrome.action.setBadgeText({ tabId, text: msg.badge || "ON" });
    chrome.action.setBadgeBackgroundColor({ tabId, color: "#0f766e" });
  } else {
    chrome.action.setBadgeText({ tabId, text: "" });
  }
}

chrome.runtime.onMessage.addListener((msg, sender, sendResponse) => {
  if (msg.type === "PAGE_STATUS") {
    updateTabBadge(sender?.tab?.id, msg);
    sendResponse({ ok: true });
    return;
  }

  (async () => {
    try {
      if (msg.type === "HEALTH") {
        sendResponse({ ok: true, data: await apiRequest("/api/v1/health") });
      } else if (msg.type === "GET_SELECTION") {
        const query = msg.docId ? `?doc_id=${encodeURIComponent(msg.docId)}` : "";
        sendResponse({ ok: true, data: await apiRequest(`/api/v1/selection${query}`) });
      } else if (msg.type === "IMPORT") {
        const data = await apiRequest("/api/v1/import", {
          method: "POST",
          body: JSON.stringify(msg.payload)
        });
        sendResponse({ ok: true, data });
      } else if (msg.type === "FETCH_REMOTE") {
        if (typeof msg.url !== "string" || !ALLOWED_FETCH_REMOTE_RE.test(msg.url)) {
          throw new Error("Blocked remote fetch URL (not in allowlist)");
        }
        const resp = await fetch(msg.url, { credentials: "include" });
        if (!resp.ok) {
          throw new Error(`HTTP ${resp.status} fetching ${msg.url}`);
        }
        if (msg.asBase64) {
          const buf = await resp.arrayBuffer();
          const bytes = new Uint8Array(buf);
          let binary = "";
          const chunk = 0x8000;
          for (let i = 0; i < bytes.length; i += chunk) {
            binary += String.fromCharCode(...bytes.subarray(i, i + chunk));
          }
          sendResponse({ ok: true, base64: btoa(binary) });
        } else {
          sendResponse({ ok: true, text: await resp.text() });
        }
      } else {
        sendResponse({ ok: false, error: `Unknown message type: ${msg.type}` });
      }
    } catch (err) {
      sendResponse({ ok: false, error: err.message || "PyBioEdit is not running" });
    }
  })();
  return true;
});
