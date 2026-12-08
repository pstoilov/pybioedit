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
  }
};
