globalThis.PyBioEditTranslatorUtils = {
  /**
   * Set a textarea's value in a React/SPA-compatible way and fire input + change events.
   */
  setTextareaValue(box, value) {
    if (!box) return false;
    const proto = Object.getOwnPropertyDescriptor(window.HTMLTextAreaElement.prototype, "value");
    if (proto?.set) {
      proto.set.call(box, value);
    } else {
      box.value = value;
    }
    box.dispatchEvent(new Event("input", { bubbles: true }));
    box.dispatchEvent(new Event("change", { bubbles: true }));
    return true;
  },

  /**
   * Replace or append sequence text in a textarea (`mode`: "replace" | "append").
   */
  applyTextareaValue(box, value, mode = "replace") {
    if (!box) return false;
    const incoming = String(value || "");
    if (mode === "append") {
      const existing = String(box.value || "").trimEnd();
      const combined = existing ? `${existing}\n${incoming}` : incoming;
      return this.setTextareaValue(box, combined);
    }
    return this.setTextareaValue(box, incoming);
  }
};
