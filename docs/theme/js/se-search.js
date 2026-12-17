/* VitePress-like search.
 *
 * The navbar search field of Calepin becomes a button ("Search ⌘K", styled in
 * theme/css/sourceestimation.css) that opens the Pagefind modal (<pagefind-modal>,
 * inserted by Calepin) instead of showing suggestions below the navbar:
 *   - click on the field, or Enter / Space / a printable key typed in it (the key starts
 *     the query);
 *   - ⌘K (macOS) or Ctrl+K (elsewhere), and `/`, from anywhere outside a text field.
 * The modal is never opened on focus: the native <dialog> gives the focus back to the field
 * when it closes, which would reopen it.
 */
(() => {
  "use strict";

  function init() {
    const field = document.querySelector("[data-calepin-search-input]");
    const form = field && field.closest("[data-calepin-search-form]");
    const modal = document.querySelector("pagefind-modal");
    if (!field || !form || !modal) return;

    const isMac = /Mac|iPhone|iPad|iPod/.test(navigator.platform);
    form.dataset.seShortcut = isMac ? "⌘ K" : "Ctrl K";
    field.readOnly = true;
    field.setAttribute("aria-haspopup", "dialog");
    field.removeAttribute("aria-expanded");

    async function openModal(query = "") {
      if (typeof modal.open !== "function" && window.customElements) {
        await customElements.whenDefined("pagefind-modal");
      }
      if (typeof modal.open !== "function") return;
      modal.open();
      if (!query) return;
      // The input of the modal is created when it opens
      const setQuery = () => {
        const input = modal.querySelector("pagefind-input input, input[type='search'], input");
        if (!input) return false;
        input.value = query;
        input.dispatchEvent(new Event("input", { bubbles: true }));
        return true;
      };
      if (!setQuery()) requestAnimationFrame(() => setQuery() || setTimeout(setQuery, 50));
    }

    field.addEventListener("click", (event) => {
      event.preventDefault();
      openModal();
    });

    field.addEventListener("keydown", (event) => {
      if (event.metaKey || event.ctrlKey || event.altKey) return;
      if (event.key === "Enter" || event.key === " ") {
        event.preventDefault();
        openModal();
      } else if (event.key.length === 1) {
        event.preventDefault();
        openModal(event.key);
      }
    });

    // Capture phase: runs before the shortcut handler of Calepin, which only focuses the field
    function isTextEntry(element) {
      if (!element || element === field) return false;
      return element.isContentEditable || ["INPUT", "SELECT", "TEXTAREA"].includes(element.tagName);
    }

    window.addEventListener("keydown", (event) => {
      if (event.altKey || event.shiftKey || isTextEntry(document.activeElement)) return;
      const modifier = isMac ? event.metaKey : event.ctrlKey;
      const shortcut = (modifier && event.key.toLowerCase() === "k") ||
        (event.key === "/" && !event.metaKey && !event.ctrlKey);
      if (!shortcut) return;
      event.preventDefault();
      event.stopPropagation();
      openModal();
    }, true);
  }

  if (document.readyState === "loading") {
    document.addEventListener("DOMContentLoaded", init);
  } else {
    init();
  }
})();
