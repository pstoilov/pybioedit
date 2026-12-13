function getMatchingTranslator() {
  const list = globalThis.PyBioEditTranslators || [];
  return list.find((t) => t.matches(window.location.href)) || null;
}

function notifyPageStatus() {
  const translator = getMatchingTranslator();
  if (!translator) {
    chrome.runtime.sendMessage({ type: "PAGE_STATUS", supported: false }).catch(() => {});
    return;
  }
  const caps = translator.detect(document, window.location.href);
  chrome.runtime
    .sendMessage({
      type: "PAGE_STATUS",
      supported: true,
      id: translator.id,
      badge: translator.badge || "ON",
      canInject: Boolean(caps.canInject),
      canExtract: Boolean(caps.canExtract)
    })
    .catch(() => {});
}

notifyPageStatus();

chrome.runtime.onMessage.addListener((msg, _sender, sendResponse) => {
  const translator = getMatchingTranslator();
  if (!translator) {
    sendResponse({ ok: false, supported: false });
    return;
  }

  if (msg.type === "DETECT") {
    const caps = translator.detect(document, window.location.href);
    sendResponse({
      ok: true,
      supported: true,
      id: translator.id,
      label: translator.label,
      badge: translator.badge || "",
      ...caps
    });
  } else if (msg.type === "INJECT") {
    const target = msg.selection || msg.active;
    const applied = translator.inject(document, target, msg.mode || "replace");
    sendResponse({ ok: applied, error: applied ? null : "Target input not found on page." });
  } else if (msg.type === "EXTRACT") {
    Promise.resolve(translator.extract(document, window.location.href))
      .then((data) => sendResponse({ ok: true, data }))
      .catch((err) => sendResponse({ ok: false, error: err?.message || "Extract failed." }));
    return true;
  }
});
