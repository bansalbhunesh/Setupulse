# SetuPulse evidence dashboard

This is the public, judge-facing dashboard for the SetuPulse validation experiment. It renders the claim boundary, validation design, held-out results, real operational states, limitations, and downloadable evidence without converting a research screen into a safety claim.

## Run locally

Node.js 22.13 or newer is required.

```bash
npm ci
npm run dev
```

## Verify the production output

```bash
npm test
```

The test command builds the production bundle and checks the rendered HTML for the central evidence and safety-boundary statements. Source evidence available to visitors is under `public/downloads/`; figures are under `public/evidence/`.

The deployed dashboard is available at [setu-pulse-india.looper2003.chatgpt.site](https://setu-pulse-india.looper2003.chatgpt.site/).
