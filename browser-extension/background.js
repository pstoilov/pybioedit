const BASE_URL = "http://127.0.0.1:27182";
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

chrome.runtime.onMessage.addListener((msg, _sender, sendResponse) => {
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
      } else {
        sendResponse({ ok: false, error: `Unknown message type: ${msg.type}` });
      }
    } catch (err) {
      sendResponse({ ok: false, error: err.message || "PyBioEdit is not running" });
    }
  })();
  return true; // Keep message channel open for async response
});
