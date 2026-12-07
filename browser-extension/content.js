function getMatchingTranslator() {
  const list = globalThis.PyBioEditTranslators || [];
  return list.find((t) => t.matches(window.location.href)) || null;
}

chrome.runtime.onMessage.addListener((msg, _sender, sendResponse) => {
  const translator = getMatchingTranslator();
  if (!translator) {
    sendResponse({ ok: false, supported: false });
    return;
  }

  if (msg.type === "DETECT") {
    const caps = translator.detect(document, window.location.href);
    sendResponse({ ok: true, supported: true, id: translator.id, label: translator.label, ...caps });
  } else if (msg.type === "INJECT") {
    const applied = translator.inject(document, msg.active);
    sendResponse({ ok: applied, error: applied ? null : "Target input not found on page." });
  } else if (msg.type === "EXTRACT") {
    sendResponse({ ok: true, data: translator.extract(document, window.location.href) });
  }
});
