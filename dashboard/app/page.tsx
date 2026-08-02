const observability = [
  { label: "High", value: 696, className: "high" },
  { label: "Medium", value: 129, className: "medium" },
  { label: "Low", value: 151, className: "low" },
  { label: "Too short / sparse", value: 2012, className: "sparse" },
];

const recovery = [
  { signal: 8, recovered: "0 / 30", recall: "0.0%" },
  { signal: 10, recovered: "1 / 30", recall: "3.3%" },
  { signal: 15, recovered: "9 / 30", recall: "30.0%" },
  { signal: 20, recovered: "20 / 30", recall: "66.7%" },
  { signal: 30, recovered: "26 / 30", recall: "86.7%" },
  { signal: 40, recovered: "28 / 30", recall: "93.3%" },
];

const cases = [
  ["Bandra–Worli Sea Link", "No repeatable candidate"],
  ["Vashi Bridge", "No repeatable candidate"],
  ["New Vashi Bridge", "No repeatable candidate"],
  ["Mulund–Airoli Bridge", "No repeatable candidate"],
  ["Ghatkopar–Mankhurd Flyover", "No repeatable candidate"],
  ["Eastern Freeway", "No repeatable candidate"],
  ["Mumbai Metro Line 1", "No repeatable candidate"],
  ["Mumbai Monorail Line 1", "No repeatable candidate"],
  ["Atal Setu", "No result — reference unavailable"],
];

const scrutiny = [
  {
    question: "Why did the original bridge candidate disappear?",
    answer:
      "The one-bridge analysis used a smaller calibration population. After 24 operational units and 81 train/holdout negative-control lines, the selected noise multiplier increased from 1.5× to 2.5×. The earlier Bandra–Worli and flyover features no longer clear the population-calibrated rule. SetuPulse reports that change instead of protecting the demo.",
  },
  {
    question: "Does 3.0% mean the system is 97% accurate?",
    answer:
      "No. It means one of 33 held-out parallel-offset controls produced an alert under this benchmark. Those offsets are proxy negatives, not verified stable monuments. Accuracy against real structural damage cannot be estimated without synchronized engineering ground truth.",
  },
  {
    question: "Are injected signals fake data?",
    answer:
      "The signal labels are synthetic by design; the radar backgrounds, coherence gaps, control noise, bridge geometries, and acquisition geometry are real. Injection recovery tests detector sensitivity under measured noise. It does not prove sensitivity to cracks, scour, fatigue, or structural damage.",
  },
  {
    question: "Why is Atal Setu a no-result?",
    answer:
      "The tested sea segment lacked a connected coherent reference component in the ascending NISAR product. The responsible state is no result. SetuPulse never converts missing phase support into a numerical health score.",
  },
  {
    question: "What did generative AI do?",
    answer:
      "Generative AI assisted research, coding, tests, and documentation. It does not create measurements or decide whether a bridge enters an inspection queue. The operational path is deterministic, parameterized, and published with machine-readable evidence.",
  },
];

export default function Home() {
  return (
    <main>
      <header className="site-header">
        <a className="wordmark" href="#top" aria-label="SetuPulse home">
          <span className="wordmark-mark" aria-hidden="true">SP</span>
          <span>SETUPULSE</span>
        </a>
        <nav aria-label="Primary navigation">
          <a href="#validation">Validation</a>
          <a href="#system">System</a>
          <a href="#scrutiny">Scrutiny</a>
        </nav>
        <a className="header-action" href="/downloads/SetuPulse_validation_report.html">
          Validation report <span aria-hidden="true">↗</span>
        </a>
      </header>

      <section className="hero validation-hero" id="top">
        <div className="hero-copy reveal reveal-one">
          <p className="eyebrow">Ideas for India 2026 · Sustainable &amp; Resilient India</p>
          <h1>Test the detector, <em>not the story.</em></h1>
          <p className="hero-lede">
            SetuPulse is now a multi-asset validation system: 2,988 mapped bridge ways, 24 real NISAR
            tests, explicit negative controls, known-signal injection, and a final result allowed to be zero.
          </p>
          <div className="hero-actions">
            <a className="primary-action" href="#validation">See the benchmark</a>
            <a className="text-action" href="/downloads/SetuPulse_validation_results.json">
              Audit machine results <span aria-hidden="true">↓</span>
            </a>
          </div>
          <dl className="catalog-proof" aria-label="Validation scale">
            <div><dt>Mapped ways</dt><dd>2,988</dd></div>
            <div><dt>Real NISAR units</dt><dd>24</dd></div>
            <div><dt>Rule sets tested</dt><dd>108</dd></div>
          </dl>
        </div>

        <div className="validation-console reveal reveal-two" aria-label="Calibrated detector evidence">
          <div className="console-heading">
            <div>
              <p className="console-kicker">Population-calibrated operating point / v2</p>
              <h2>Detector ledger</h2>
            </div>
            <span className="watch-status validated"><i aria-hidden="true" /> Holdout tested</span>
          </div>
          <div className="gate-statement">
            <span>Alert only when</span>
            <strong>max(12 mm, 2.5 × local noise)</strong>
            <small>repeats in two same-orbit observations</small>
          </div>
          <div className="gate-grid">
            <div><span>Coherence</span><strong>≥ 0.35</strong><small>measured, not inferred</small></div>
            <div><span>Spatial support</span><strong>≥ 6 px</strong><small>inside a 100 m window</small></div>
            <div><span>Training controls</span><strong>2 / 48</strong><small>4.2% alerted</small></div>
            <div><span>Held-out controls</span><strong>1 / 33</strong><small>3.0% alerted</small></div>
          </div>
          <div className="zero-verdict">
            <span>Final calibrated candidates</span>
            <strong>0</strong>
            <p>Zero is a valid output. It does not establish safety.</p>
          </div>
        </div>
      </section>

      <section className="decision-strip validation-decision" aria-labelledby="decision-title">
        <div className="decision-number">24</div>
        <div className="decision-copy">
          <p className="eyebrow">Real operational screens</p>
          <h2 id="decision-title">No calibrated movement candidate survived.</h2>
          <p>The system rejected the earlier weak demo signals after broader noise calibration.</p>
        </div>
        <div className="decision-facts">
          <div><span>No repeatable candidate</span><strong>23 units</strong></div>
          <div><span>Explicit no result</span><strong>1 unit</strong></div>
          <div><span>Safety conclusions</span><strong>0 permitted</strong></div>
        </div>
      </section>

      <section className="evidence-section" id="validation">
        <div className="section-intro">
          <p className="eyebrow">Real backgrounds · hidden holdout · competing data sources</p>
          <h2>Falsifiable before scalable.</h2>
          <p>
            Thresholds were selected on asset-level training units, then frozen for held-out bridges.
            Nearby parallel lines test false alerts; known localized signals test recovery in real radar noise.
          </p>
        </div>
        <figure className="evidence-figure validation-figure">
          <img
            src="/evidence/validation-benchmark.png"
            alt="SetuPulse validation benchmark showing bridge observability, independent dataset agreement, injected signal recovery, and operational outcomes"
          />
          <figcaption>
            <span>2,988 OSM ways · 13 seasonal Sentinel layers · published PS prediction</span>
            <span>3 NISAR GUNWs · 81 controls · 90 held-out injection trials</span>
          </figcaption>
        </figure>

        <div className="validation-grid">
          <article>
            <p className="eyebrow">Held-out false alerts</p>
            <strong className="validation-number">3.0%</strong>
            <p>One of 33 negative controls alerted. It is reported, not removed.</p>
          </article>
          <article>
            <p className="eyebrow">20 mm recovery</p>
            <strong className="validation-number">66.7%</strong>
            <p>Twenty of 30 known localized signals were recovered in real noise.</p>
          </article>
          <article>
            <p className="eyebrow">40 mm recovery</p>
            <strong className="validation-number">93.3%</strong>
            <p>Two trials still failed—mostly where coherent spatial support was insufficient.</p>
          </article>
        </div>

        <div className="recovery-table" role="table" aria-label="Held-out signal recovery">
          <div className="recovery-row recovery-head" role="row">
            <span role="columnheader">Injected signal</span><span role="columnheader">Recovered</span><span role="columnheader">Held-out recall</span>
          </div>
          {recovery.map((row) => (
            <div className="recovery-row" role="row" key={row.signal}>
              <span role="cell">{row.signal} mm</span><span role="cell">{row.recovered}</span><strong role="cell">{row.recall}</strong>
            </div>
          ))}
        </div>
      </section>

      <section className="system-section" id="system">
        <div className="section-intro compact">
          <p className="eyebrow">National observability before anomaly detection</p>
          <h2>Most mapped ways are not ready for scoring.</h2>
          <p>
            Every bridge-tagged way in the tile is tested against measured seasonal coherence and an
            independent published persistent-scatterer prediction. Short or sparse ways stop here.
          </p>
        </div>
        <div className="observability-bars" aria-label="Bridge observability classes">
          {observability.map((item) => (
            <div className={`observability-row ${item.className}`} key={item.label}>
              <span>{item.label}</span><strong>{item.value.toLocaleString("en-IN")}</strong>
              <i style={{ width: `${Math.max(5, (item.value / 2988) * 100)}%` }} aria-hidden="true" />
            </div>
          ))}
        </div>

        <div className="dataset-ledger">
          <article><span>01</span><h3>Map population</h3><p>OpenStreetMap geometry and lifecycle tags.</p></article>
          <article><span>02</span><h3>Radar visibility</h3><p>Four seasons each of long-term coherence, 12-day coherence, and amplitude.</p></article>
          <article><span>03</span><h3>Independent check</h3><p>Published Asia persistent-scatterer counts and monitoring classes.</p></article>
          <article><span>04</span><h3>Context only</h3><p>Landslide, subsidence, acquisition footprints, and NASA POWER weather.</p></article>
          <article><span>05</span><h3>Movement screen</h3><p>Three real NISAR GUNWs with phase corrections and orbit geometry.</p></article>
          <article><span>06</span><h3>Human queue</h3><p>Only calibrated repeat candidates can request engineering review.</p></article>
        </div>

        <div className="case-register">
          <div className="case-register-head"><span>Representative real case</span><span>Final calibrated state</span></div>
          {cases.map(([name, status]) => (
            <div className="case-register-row" key={name}><strong>{name}</strong><span>{status}</span></div>
          ))}
          <a href="/downloads/SetuPulse_operational_cases.csv">Download all 24 operational cases <span aria-hidden="true">↓</span></a>
        </div>
      </section>

      <section className="scrutiny-section" id="scrutiny">
        <div className="section-intro compact">
          <p className="eyebrow">Built for the hostile question</p>
          <h2>What the benchmark does not prove.</h2>
          <p>Every answer separates observability, detector performance, engineering ground truth, and forbidden claims.</p>
        </div>
        <div className="scrutiny-list">
          {scrutiny.map((item, index) => (
            <details key={item.question} open={index === 0}>
              <summary><span>{String(index + 1).padStart(2, "0")}</span>{item.question}<i aria-hidden="true">+</i></summary>
              <div><p>{item.answer}</p></div>
            </details>
          ))}
        </div>
      </section>

      <section className="audit-section">
        <div>
          <p className="eyebrow">Reproduce the rejection</p>
          <h2>Audit why nothing alerted.</h2>
        </div>
        <div className="audit-ledger">
          <div><span>Population</span><strong>2,988 mapped ways</strong><small>No famous-bridge-only selection</small></div>
          <div><span>Calibration</span><strong>108 operating points</strong><small>Asset-level 70/30 deterministic split</small></div>
          <div><span>Public inputs</span><strong>All 3 / 3 NISAR GUNWs</strong><small>Plus 17 auxiliary raster layers</small></div>
          <div><span>AI use</span><strong>Assisted, disclosed</strong><small>No language model in the decision path</small></div>
        </div>
        <div className="download-row validation-downloads">
          <a href="/downloads/SetuPulse_validation_report.html">Open validation report <span>↗</span></a>
          <a href="/downloads/SetuPulse_validation_results.json" download>Download full results <span>↓</span></a>
          <a href="/downloads/SetuPulse_bridge_inventory.csv" download>Download 2,988-way inventory <span>↓</span></a>
          <a href="/downloads/setupulse_engine.py" download>Download engine code <span>↓</span></a>
        </div>
      </section>

      <footer>
        <div className="footer-statement">Evidence can say no.</div>
        <div className="footer-meta">
          <span>SetuPulse validation build · Mumbai–Konkan · 2026</span>
          <a href="https://hyp3-docs.asf.alaska.edu/nisar-docs/gunw/" target="_blank" rel="noreferrer">NISAR product guide ↗</a>
          <a href="https://doi.org/10.5281/zenodo.15797030" target="_blank" rel="noreferrer">Published benchmark data ↗</a>
        </div>
      </footer>
    </main>
  );
}
