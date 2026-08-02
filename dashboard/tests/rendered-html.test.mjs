import assert from "node:assert/strict";
import { access, readFile } from "node:fs/promises";
import test from "node:test";

async function render() {
  const workerUrl = new URL("../dist/server/index.js", import.meta.url);
  workerUrl.searchParams.set("test", `${process.pid}-${Date.now()}`);
  const { default: worker } = await import(workerUrl.href);

  return worker.fetch(
    new Request("https://setu-pulse.example/", { headers: { accept: "text/html" } }),
    { ASSETS: { fetch: async () => new Response("Not found", { status: 404 }) } },
    { waitUntil() {}, passThroughOnException() {} },
  );
}

test("server-renders the SetuPulse evidence dashboard", async () => {
  const response = await render();
  assert.equal(response.status, 200);
  assert.match(response.headers.get("content-type") ?? "", /^text\/html\b/i);

  const html = await response.text();
  assert.match(html, /<title>SetuPulse[^<]*falsifiable bridge-observability system<\/title>/i);
  assert.match(html, /Test the detector/);
  assert.match(html, /2,988 mapped bridge ways/);
  assert.match(html, /Held-out controls/);
  assert.match(html, /3\.0% alerted/);
  assert.match(html, /Final calibrated candidates/);
  assert.match(html, /Generative AI assisted research, coding, tests, and documentation/);
  assert.doesNotMatch(html, /codex-preview|Your site is taking shape|react-loading-skeleton/);
});

test("ships evidence, audit downloads, metadata, and accessible source", async () => {
  const [page, layout, packageJson] = await Promise.all([
    readFile(new URL("../app/page.tsx", import.meta.url), "utf8"),
    readFile(new URL("../app/layout.tsx", import.meta.url), "utf8"),
    readFile(new URL("../package.json", import.meta.url), "utf8"),
  ]);

  assert.match(page, /role="table"/);
  assert.match(page, /aria-label="Bridge observability classes"/);
  assert.match(page, /<details/);
  assert.match(layout, /openGraph/);
  assert.match(layout, /\/og\.png/);
  assert.doesNotMatch(packageJson, /react-loading-skeleton/);

  await Promise.all([
    access(new URL("../public/evidence/validation-benchmark.png", import.meta.url)),
    access(new URL("../public/downloads/SetuPulse_validation_results.json", import.meta.url)),
    access(new URL("../public/downloads/SetuPulse_validation_report.html", import.meta.url)),
    access(new URL("../public/downloads/SetuPulse_bridge_inventory.csv", import.meta.url)),
    access(new URL("../public/downloads/SetuPulse_operational_cases.csv", import.meta.url)),
    access(new URL("../public/downloads/setupulse_engine.py", import.meta.url)),
    access(new URL("../public/og.png", import.meta.url)),
  ]);
});
