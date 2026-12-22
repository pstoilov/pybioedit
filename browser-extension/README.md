# PyBioEdit Browser Connector

A lightweight Manifest V3 browser extension that bridges online bioinformatics tools (such as NCBI BLAST and the UCSC Genome Browser) with the local PyBioEdit desktop application.

## Install

* **Chrome / Edge / Brave:** [PyBioEdit Connector on the Chrome Web Store](https://chromewebstore.google.com/detail/pybioedit-connector/epfagpjdibpkjinldpejommoalpljlkj)
* **Firefox (109+):** [PyBioEdit Connector on Firefox Add-ons (AMO)](https://addons.mozilla.org/en-US/firefox/addon/pybioedit-connector/)

## Local Installation (Development)

### Chrome / Edge
1. Open `chrome://extensions` (or `edge://extensions`).
2. Enable **Developer mode**.
3. Click **Load unpacked** and select this `browser-extension/` directory.

### Firefox
1. Open `about:debugging#/runtime/this-firefox`.
2. Click **Load Temporary Add-on...** and select `browser-extension/manifest.json`.

## Privacy
This extension collects no telemetry and communicates exclusively with `http://127.0.0.1:27182` on your local machine.
