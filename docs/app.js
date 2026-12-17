/* fun-miRBench interactive leaderboard & inline SVG charts (zero external dependencies) */
(function () {
  "use strict";

  const CURVE_COLORS = [
    "#1F77B4", "#FF7F0E", "#2CA02C", "#D62728", "#9467BD",
    "#17BECF", "#E377C2", "#BCBD22", "#8C564B", "#0F766E"
  ];
  const MARKERS = ["circle", "square", "triangle", "diamond", "plus", "cross", "triDown", "triLeft", "triRight", "star"];

  const state = {
    data: null,
    typeFilter: "all",
    sortKey: "auroc_d05",
    sortDir: "desc",
    colors: {},
    markers: {}
  };

  const tooltip = document.getElementById("tooltip");

  function showTip(evt, html) {
    tooltip.innerHTML = html;
    tooltip.style.display = "block";
    const pad = 12;
    const x = Math.min(window.innerWidth - tooltip.offsetWidth - pad, evt.clientX + 14);
    const y = Math.min(window.innerHeight - tooltip.offsetHeight - pad, evt.clientY + 14);
    tooltip.style.left = Math.max(pad, x) + "px";
    tooltip.style.top = Math.max(pad, y) + "px";
  }

  function hideTip() {
    tooltip.style.display = "none";
  }

  function escapeHtml(str) {
    return String(str)
      .replace(/&/g, "&amp;")
      .replace(/</g, "&lt;")
      .replace(/>/g, "&gt;")
      .replace(/"/g, "&quot;");
  }

  function fmt(v, digits = 3) {
    if (v === null || v === undefined || Number.isNaN(v)) return "—";
    const s = Number(v).toFixed(digits);
    return /^-\s*0\.0+$/.test(s) ? s.slice(1) : s;
  }

  function fmtPct(v) {
    return v === null || v === undefined || Number.isNaN(v) ? "—" : (Number(v) * 100).toFixed(1) + "%";
  }

  function assignVisuals(predictors) {
    // Match funmirbench.plots.tool_colors: sorted tool_id order for colors, file order for markers.
    const sortedIds = predictors.map((p) => p.predictor).slice().sort();
    sortedIds.forEach((id, i) => {
      state.colors[id] = CURVE_COLORS[i % CURVE_COLORS.length];
    });
    predictors.forEach((p, i) => {
      state.markers[p.predictor] = MARKERS[i % MARKERS.length];
    });
  }

  function markerPath(kind, cx, cy, r) {
    switch (kind) {
      case "square":
        return `<rect x="${cx - r}" y="${cy - r}" width="${2 * r}" height="${2 * r}"`;
      case "triangle":
        return `<polygon points="${cx},${cy - r * 1.15} ${cx - r * 1.1},${cy + r * 0.9} ${cx + r * 1.1},${cy + r * 0.9}"`;
      case "diamond":
        return `<polygon points="${cx},${cy - r * 1.2} ${cx + r * 1.1},${cy} ${cx},${cy + r * 1.2} ${cx - r * 1.1},${cy}"`;
      case "plus": {
        const w = r * 0.45;
        return `<polygon points="${cx - w},${cy - r} ${cx + w},${cy - r} ${cx + w},${cy - w} ${cx + r},${cy - w} ${cx + r},${cy + w} ${cx + w},${cy + w} ${cx + w},${cy + r} ${cx - w},${cy + r} ${cx - w},${cy + w} ${cx - r},${cy + w} ${cx - r},${cy - w} ${cx - w},${cy - w}"`;
      }
      case "triDown":
        return `<polygon points="${cx - r * 1.1},${cy - r * 0.9} ${cx + r * 1.1},${cy - r * 0.9} ${cx},${cy + r * 1.15}"`;
      default:
        return `<circle cx="${cx}" cy="${cy}" r="${r}"`;
    }
  }

  function drawMarker(kind, cx, cy, r, fill, stroke = "#1f2937", sw = 0.8, extraAttrs = "") {
    return `${markerPath(kind, cx, cy, r)} fill="${fill}" stroke="${stroke}" stroke-width="${sw}" ${extraAttrs}/>`;
  }

  function quantile(sorted, q) {
    if (!sorted.length) return NaN;
    const pos = (sorted.length - 1) * q;
    const base = Math.floor(pos);
    const rest = pos - base;
    if (sorted[base + 1] !== undefined) {
      return sorted[base] + rest * (sorted[base + 1] - sorted[base]);
    }
    return sorted[base];
  }

  function niceTicks(minVal, maxVal, count = 5) {
    if (!Number.isFinite(minVal) || !Number.isFinite(maxVal)) return [0, 1];
    if (minVal === maxVal) return [minVal - 0.1, minVal, minVal + 0.1];
    const span = maxVal - minVal;
    const rough = span / Math.max(1, count - 1);
    const pow10 = Math.pow(10, Math.floor(Math.log10(rough)));
    const mult = rough / pow10;
    const step = (mult <= 1.5 ? 1 : mult <= 3 ? 2 : mult <= 7 ? 5 : 10) * pow10;
    const start = Math.floor(minVal / step) * step;
    const end = Math.ceil(maxVal / step) * step;
    const ticks = [];
    for (let v = start; v <= end + step * 0.25; v += step) {
      ticks.push(Number(v.toFixed(6)));
    }
    return ticks;
  }

  function renderStats() {
    const dt = state.data.generated_at ? state.data.generated_at.slice(0, 10) : "";
    document.getElementById("footer-meta").textContent = `fun-miRBench · updated ${dt}`;
  }

  function getSortValue(p, key) {
    const perf = p.performance.all || {};
    switch (key) {
      case "name": return p.name.toLowerCase();
      case "auroc_d05": return perf.auroc_d05?.mean ?? -Infinity;
      case "spearman_shrunk": return perf.spearman_shrunk?.mean ?? -Infinity;
      case "spearman_above_decoys_shrunk": return perf.spearman_above_decoys_shrunk?.mean ?? -Infinity;
      case "wins_auroc": return (p.wins?.auroc_d05 ?? 0) + (p.wins?.spearman_shrunk ?? 0) * 1e-4;
      case "gene_coverage": return p.coverage?.gene_coverage?.fraction ?? -Infinity;
      case "responsive_pair_coverage": return p.coverage?.responsive_pair_coverage?.fraction ?? -Infinity;
      case "recall_max": {
        const last = p.recovery && p.recovery.length ? p.recovery[p.recovery.length - 1] : null;
        return last?.mean_recall ?? -Infinity;
      }
      default: return 0;
    }
  }

  function renderTable() {
    const predictors = state.data.predictors;

    const filtered = predictors.filter((p) => {
      const isBase = Boolean(p.submission?.official_baseline);
      if (state.typeFilter === "baseline" && !isBase) return false;
      if (state.typeFilter === "community" && isBase) return false;
      return true;
    });

    filtered.sort((a, b) => {
      const va = getSortValue(a, state.sortKey);
      const vb = getSortValue(b, state.sortKey);
      if (typeof va === "string" && typeof vb === "string") {
        return state.sortDir === "asc" ? va.localeCompare(vb) : vb.localeCompare(va);
      }
      return state.sortDir === "asc" ? va - vb : vb - va;
    });

    // Identify best value per numeric column among visible predictors.
    const best = {};
    ["auroc_d05", "spearman_shrunk", "spearman_above_decoys_shrunk", "gene_coverage", "responsive_pair_coverage", "recall_max"]
      .forEach((k) => {
        const vals = filtered.map((p) => getSortValue(p, k)).filter((v) => Number.isFinite(v));
        best[k] = vals.length ? Math.max(...vals) : null;
      });

    // Update header sort arrows
    document.querySelectorAll("#leaderboard-table th.sortable").forEach((th) => {
      const existing = th.querySelector(".sort-indicator");
      if (existing) existing.remove();
      if (th.dataset.sort === state.sortKey) {
        const span = document.createElement("span");
        span.className = "sort-indicator";
        span.textContent = state.sortDir === "desc" ? "▼" : "▲";
        th.appendChild(span);
      }
    });

    const tbody = document.getElementById("leaderboard-body");
    if (!filtered.length) {
      tbody.innerHTML = `<tr><td colspan="9" style="text-align:center;color:#64748b;padding:24px;">No predictors match this filter.</td></tr>`;
      return;
    }

    tbody.innerHTML = filtered.map((p, idx) => {
      const perf = p.performance.all || {};
      const sub = p.submission || {};
      const isBase = Boolean(sub.official_baseline);
      const col = state.colors[p.predictor];
      const recLast = p.recovery && p.recovery.length ? p.recovery[p.recovery.length - 1] : null;

      const cellMetric = (key, m) => {
        const val = m?.mean;
        const isBest = best[key] !== null && val !== null && val !== undefined && Math.abs(val - best[key]) < 1e-12;
        const ci = (m?.ci95_low !== null && m?.ci95_high !== null && m?.ci95_low !== undefined)
          ? `[${fmt(m.ci95_low)}, ${fmt(m.ci95_high)}]` : "";
        return `<td class="num"><span class="metric-val ${isBest ? "best" : ""}">${fmt(val)}</span>${ci ? `<span class="metric-ci">${ci}</span>` : ""}</td>`;
      };

      const gCov = p.coverage.gene_coverage.fraction;
      const rCov = p.coverage.responsive_pair_coverage.fraction;
      const recVal = recLast?.mean_recall;

      const links = [];
      if (sub.repo_url) {
        links.push(`<a href="${escapeHtml(sub.repo_url)}" target="_blank" rel="noopener">Code</a>`);
      }
      if (sub.paper_url) {
        links.push(`<a href="${escapeHtml(sub.paper_url)}" target="_blank" rel="noopener">Paper</a>`);
      }
      if (!isBase && sub.submitted_by) {
        links.push(`<span>by @${escapeHtml(sub.submitted_by)}</span>`);
      }
      if (!isBase && sub.submitted_at) {
        links.push(`<span>${escapeHtml(sub.submitted_at.slice(0, 10))}</span>`);
      }

      return `<tr>
        <td class="rank-cell">${idx + 1}</td>
        <td>
          <div class="predictor-cell">
            <div class="predictor-title">
              <span class="color-dot" style="background:${col}"></span>
              <span>${escapeHtml(p.name)}</span>
              ${isBase ? "" : `<span class="badge badge-community">community</span>`}
            </div>
            <div class="predictor-meta">${links.join("")}</div>
          </div>
        </td>
        ${cellMetric("auroc_d05", perf.auroc_d05)}
        ${cellMetric("spearman_shrunk", perf.spearman_shrunk)}
        ${cellMetric("spearman_above_decoys_shrunk", perf.spearman_above_decoys_shrunk)}
        <td class="num"><span class="metric-val">${p.wins.auroc_d05} / ${p.wins.spearman_shrunk}</span></td>
        <td class="num"><span class="metric-val ${Math.abs(gCov - best.gene_coverage) < 1e-12 ? "best" : ""}">${fmtPct(gCov)}</span><span class="metric-ci">${p.coverage.experiments_retained}/${p.coverage.experiments_total} exps</span></td>
        <td class="num"><span class="metric-val ${Math.abs(rCov - best.responsive_pair_coverage) < 1e-12 ? "best" : ""}">${fmtPct(rCov)}</span></td>
        <td class="num"><span class="metric-val ${recVal !== null && Math.abs(recVal - best.recall_max) < 1e-12 ? "best" : ""}">${fmt(recVal)}</span></td>
      </tr>`;
    }).join("");
  }

  function renderLegends() {
    const predictors = state.data.predictors;
    const htmlColor = predictors.map((p) => {
      const col = state.colors[p.predictor];
      return `<span class="legend-item"><span class="color-dot" style="background:${col}"></span>${escapeHtml(p.name)}</span>`;
    }).join("");
    document.getElementById("legend-performance").innerHTML = htmlColor;
    document.getElementById("legend-coverage").innerHTML = htmlColor;

    const htmlMarkers = predictors.map((p) => {
      const col = state.colors[p.predictor];
      const mk = state.markers[p.predictor];
      const icon = `<svg width="16" height="16" viewBox="0 0 16 16">${drawMarker(mk, 8, 8, 5, col)}</svg>`;
      return `<span class="legend-item">${icon}${escapeHtml(p.name)}</span>`;
    }).join("");
    document.getElementById("legend-recovery").innerHTML = htmlMarkers;
  }

  function renderBoxPlot(containerId, metric, label, zeroLine = false) {
    const predictors = state.data.predictors;
    const W = 520, H = 290;
    const M = { l: 54, r: 16, t: 14, b: 18 };
    const pw = W - M.l - M.r, ph = H - M.t - M.b;

    const allVals = [];
    const series = predictors.map((p) => {
      const pts = p.per_experiment
        .filter((r) => r[metric] !== null && r[metric] !== undefined)
        .map((r) => ({ eid: r.experiment_id, val: Number(r[metric]) }));
      pts.forEach((pt) => allVals.push(pt.val));
      return { p, pts };
    });

    const minV = allVals.length ? Math.min(...allVals) : 0;
    const maxV = allVals.length ? Math.max(...allVals) : 1;
    const pad = (maxV - minV || 0.2) * 0.08;
    const yLo = minV - pad, yHi = maxV + pad;
    const ticks = niceTicks(yLo, yHi, 5);
    const domLo = Math.min(yLo, ticks[0]);
    const domHi = Math.max(yHi, ticks[ticks.length - 1]);
    const sy = (v) => M.t + ph - ((v - domLo) / (domHi - domLo)) * ph;

    const slot = pw / Math.max(1, predictors.length);
    const boxW = Math.min(54, slot * 0.56);

    let svg = `<svg viewBox="0 0 ${W} ${H}" role="img" aria-label="${escapeHtml(label)}">`;
    ticks.forEach((t) => {
      const y = sy(t);
      if (y >= M.t - 2 && y <= M.t + ph + 2) {
        svg += `<line x1="${M.l}" y1="${y}" x2="${W - M.r}" y2="${y}" stroke="#e2e8f0" stroke-width="1"/>`;
        svg += `<text x="${M.l - 8}" y="${y + 4}" text-anchor="end" font-size="11.5" fill="#334155">${t.toFixed(Math.abs(t) < 1 && t !== 0 ? 2 : 1)}</text>`;
      }
    });
    if (zeroLine && domLo < 0 && domHi > 0) {
      const y0 = sy(0);
      svg += `<line x1="${M.l}" y1="${y0}" x2="${W - M.r}" y2="${y0}" stroke="#94a3b8" stroke-width="1.2" stroke-dasharray="4 3"/>`;
    }
    svg += `<line x1="${M.l}" y1="${M.t}" x2="${M.l}" y2="${M.t + ph}" stroke="#334155" stroke-width="1.1"/>`;
    svg += `<line x1="${M.l}" y1="${M.t + ph}" x2="${W - M.r}" y2="${M.t + ph}" stroke="#334155" stroke-width="1.1"/>`;

    series.forEach(({ p, pts }, i) => {
      const cx = M.l + slot * (i + 0.5);
      const col = state.colors[p.predictor];
      const vals = pts.map((pt) => pt.val).sort((a, b) => a - b);
      if (!vals.length) return;
      const q1 = quantile(vals, 0.25);
      const med = quantile(vals, 0.5);
      const q3 = quantile(vals, 0.75);
      const iqr = q3 - q1;
      const wLo = vals.find((v) => v >= q1 - 1.5 * iqr) ?? vals[0];
      const wHi = [...vals].reverse().find((v) => v <= q3 + 1.5 * iqr) ?? vals[vals.length - 1];

      svg += `<line x1="${cx}" y1="${sy(wLo)}" x2="${cx}" y2="${sy(wHi)}" stroke="#64748b" stroke-width="1.1"/>`;
      svg += `<line x1="${cx - boxW * 0.28}" y1="${sy(wLo)}" x2="${cx + boxW * 0.28}" y2="${sy(wLo)}" stroke="#64748b" stroke-width="1.1"/>`;
      svg += `<line x1="${cx - boxW * 0.28}" y1="${sy(wHi)}" x2="${cx + boxW * 0.28}" y2="${sy(wHi)}" stroke="#64748b" stroke-width="1.1"/>`;
      svg += `<rect x="${cx - boxW / 2}" y="${sy(q3)}" width="${boxW}" height="${Math.max(1, sy(q1) - sy(q3))}" fill="${col}" fill-opacity="0.25" stroke="${col}" stroke-width="1.2"/>`;
      svg += `<line x1="${cx - boxW / 2}" y1="${sy(med)}" x2="${cx + boxW / 2}" y2="${sy(med)}" stroke="#1e293b" stroke-width="1.8"/>`;

      const spread = boxW * 0.22;
      pts.forEach((pt, j) => {
        const jx = pts.length > 1 ? -spread + (2 * spread * j) / (pts.length - 1) : 0;
        svg += `<circle cx="${(cx + jx).toFixed(1)}" cy="${sy(pt.val).toFixed(1)}" r="3.4" fill="${col}" fill-opacity="0.78" stroke="#ffffff" stroke-width="0.6" class="tip-target" data-tip="${escapeHtml(`<strong>${p.name}</strong><br>${pt.eid}<br>${label}: ${pt.val.toFixed(4)}`)}"/>`;
      });
    });

    svg += `</svg>`;
    document.getElementById(containerId).innerHTML = svg;
  }

  function renderWinsPlot() {
    const predictors = state.data.predictors;
    const W = 520, H = 290;
    const M = { l: 18, r: 18, t: 38, b: 20 };
    const pw = W - M.l - M.r;
    const rows = [
      { key: "auroc_d05", label: "AUROC" },
      { key: "spearman_shrunk", label: "Spearman ρ" },
      { key: "precision_at_50_recall", label: "Precision at 50% recall" }
    ];
    const barH = 38;
    const rowGap = 78;

    let svg = `<svg viewBox="0 0 ${W} ${H}" role="img" aria-label="Experiments ranked first">`;
    rows.forEach((row, rIdx) => {
      const y = M.t + rIdx * rowGap;
      svg += `<text x="${M.l}" y="${y - 9}" font-size="13" font-weight="600" fill="#1e293b">${row.label}</text>`;
      const total = predictors.reduce((acc, p) => acc + (p.wins?.[row.key] || 0), 0);
      let left = M.l;
      predictors.forEach((p) => {
        const cnt = p.wins?.[row.key] || 0;
        if (!cnt || !total) return;
        const w = (cnt / total) * pw;
        const col = state.colors[p.predictor];
        svg += `<rect x="${left.toFixed(1)}" y="${y}" width="${w.toFixed(1)}" height="${barH}" fill="${col}" fill-opacity="0.62" stroke="#ffffff" stroke-width="2" class="tip-target" data-tip="${escapeHtml(`<strong>${p.name}</strong><br>${row.label}: ranked 1st in ${cnt} / ${total} experiments`)}"/>`;
        if (w >= 24) {
          svg += `<text x="${(left + w / 2).toFixed(1)}" y="${y + barH / 2 + 5}" text-anchor="middle" font-size="13" font-weight="700" fill="#0f172a" pointer-events="none">${cnt}</text>`;
        }
        left += w;
      });
    });
    svg += `</svg>`;
    document.getElementById("plot-wins").innerHTML = svg;
  }

  function renderCoveragePlots() {
    const predictors = state.data.predictors;
    const W = 520, H = 290;
    const M = { l: 52, r: 16, t: 24, b: 44 };
    const pw = W - M.l - M.r, ph = H - M.t - M.b;
    const sy = (pct) => M.t + ph - (pct / 112) * ph;
    const slot = pw / Math.max(1, predictors.length);
    const bw = Math.min(62, slot * 0.62);

    const gridAndAxes = (ylabel) => {
      let s = "";
      [0, 20, 40, 60, 80, 100].forEach((t) => {
        const y = sy(t);
        s += `<line x1="${M.l}" y1="${y}" x2="${W - M.r}" y2="${y}" stroke="#e2e8f0" stroke-width="1"/>`;
        s += `<text x="${M.l - 8}" y="${y + 4}" text-anchor="end" font-size="11.5" fill="#334155">${t}</text>`;
      });
      s += `<line x1="${M.l}" y1="${M.t}" x2="${M.l}" y2="${M.t + ph}" stroke="#334155" stroke-width="1.1"/>`;
      s += `<line x1="${M.l}" y1="${M.t + ph}" x2="${W - M.r}" y2="${M.t + ph}" stroke="#334155" stroke-width="1.1"/>`;
      s += `<text x="15" y="${M.t + ph / 2}" text-anchor="middle" font-size="12" font-weight="600" fill="#334155" transform="rotate(-90 15 ${M.t + ph / 2})">${ylabel}</text>`;
      return s;
    };

    // Gene coverage
    let svg1 = `<svg viewBox="0 0 ${W} ${H}" role="img" aria-label="Gene coverage">${gridAndAxes("Genes covered (%)")}`;
    predictors.forEach((p, i) => {
      const cx = M.l + slot * (i + 0.5);
      const col = state.colors[p.predictor];
      const pct = (p.coverage.gene_coverage.fraction || 0) * 100;
      const y = sy(pct);
      svg1 += `<rect x="${(cx - bw / 2).toFixed(1)}" y="${y.toFixed(1)}" width="${bw.toFixed(1)}" height="${(sy(0) - y).toFixed(1)}" fill="${col}" fill-opacity="0.75" stroke="${col}" stroke-width="1" class="tip-target" data-tip="${escapeHtml(`<strong>${p.name}</strong><br>Genes: ${p.coverage.gene_coverage.scored.toLocaleString()} / ${p.coverage.gene_coverage.total.toLocaleString()} (${pct.toFixed(1)}%)<br>Experiments retained: ${p.coverage.experiments_retained}/${p.coverage.experiments_total}`)}"/>`;
      svg1 += `<text x="${cx.toFixed(1)}" y="${(y - 5).toFixed(1)}" text-anchor="middle" font-size="11.5" font-weight="700" fill="#0f172a">${pct.toFixed(1)}%</text>`;
      svg1 += `<text x="${cx.toFixed(1)}" y="${M.t + ph + 16}" text-anchor="middle" font-size="11" fill="#334155">${p.coverage.experiments_retained}/${p.coverage.experiments_total}</text>`;
    });
    svg1 += `<text x="${M.l + pw / 2}" y="${H - 6}" text-anchor="middle" font-size="11.5" font-weight="600" fill="#334155">Experiments retained</text></svg>`;
    document.getElementById("plot-gene-cov").innerHTML = svg1;

    // Pair coverage
    let svg2 = `<svg viewBox="0 0 ${W} ${H}" role="img" aria-label="miRNA-gene pair coverage">${gridAndAxes("Pairs covered (%)")}`;
    svg2 += `<rect x="${M.l + pw / 2 - 145}" y="4" width="12" height="10" fill="#475569" fill-opacity="0.75"/>`;
    svg2 += `<text x="${M.l + pw / 2 - 128}" y="13" font-size="11" fill="#334155">No-response pairs</text>`;
    svg2 += `<rect x="${M.l + pw / 2 + 12}" y="4" width="12" height="10" fill="#475569" fill-opacity="0.38"/>`;
    svg2 += `<text x="${M.l + pw / 2 + 29}" y="13" font-size="11" fill="#334155">Responsive pairs</text>`;
    predictors.forEach((p, i) => {
      const cx = M.l + slot * (i + 0.5);
      const col = state.colors[p.predictor];
      const lo = (p.coverage.no_response_pair_coverage.fraction || 0) * 100;
      const hi = (p.coverage.responsive_pair_coverage.fraction || 0) * 100;
      const tip = escapeHtml(`<strong>${p.name}</strong><br>Responsive pairs: ${hi.toFixed(1)}%<br>No-response pairs: ${lo.toFixed(1)}%`);
      svg2 += `<rect x="${(cx - bw / 2).toFixed(1)}" y="${sy(lo).toFixed(1)}" width="${bw.toFixed(1)}" height="${(sy(0) - sy(lo)).toFixed(1)}" fill="${col}" fill-opacity="0.75" stroke="${col}" stroke-width="1" class="tip-target" data-tip="${tip}"/>`;
      if (hi > lo) {
        svg2 += `<rect x="${(cx - bw / 2).toFixed(1)}" y="${sy(hi).toFixed(1)}" width="${bw.toFixed(1)}" height="${(sy(lo) - sy(hi)).toFixed(1)}" fill="${col}" fill-opacity="0.38" stroke="${col}" stroke-width="1" class="tip-target" data-tip="${tip}"/>`;
      }
      svg2 += `<text x="${cx.toFixed(1)}" y="${(sy(Math.max(lo, hi)) - 5).toFixed(1)}" text-anchor="middle" font-size="11.5" font-weight="700" fill="#0f172a">${hi.toFixed(1)}%</text>`;
      if (lo >= 12) {
        svg2 += `<text x="${cx.toFixed(1)}" y="${(sy(lo / 2) + 4).toFixed(1)}" text-anchor="middle" font-size="11" font-weight="700" fill="#0f172a">${lo.toFixed(1)}%</text>`;
      }
    });
    svg2 += `</svg>`;
    document.getElementById("plot-pair-cov").innerHTML = svg2;
  }

  function renderRecoveryPlots() {
    const predictors = state.data.predictors;
    const budgets = state.data.metadata.budgets || [];
    const W = 520, H = 300;
    const M = { l: 56, r: 18, t: 16, b: 46 };
    const pw = W - M.l - M.r, ph = H - M.t - M.b;

    // Left: Recovery by prediction budget (log x-axis)
    const logMin = Math.log10(Math.min(...budgets));
    const logMax = Math.log10(Math.max(...budgets));
    const sx = (b) => M.l + ((Math.log10(b) - logMin) / (logMax - logMin || 1)) * pw;
    const sy = (r) => M.t + ph - (r / 1.02) * ph;

    let svg1 = `<svg viewBox="0 0 ${W} ${H}" role="img" aria-label="Recovery by prediction budget">`;
    [0, 0.2, 0.4, 0.6, 0.8, 1.0].forEach((t) => {
      const y = sy(t);
      svg1 += `<line x1="${M.l}" y1="${y}" x2="${W - M.r}" y2="${y}" stroke="#e2e8f0" stroke-width="1"/>`;
      svg1 += `<text x="${M.l - 8}" y="${y + 4}" text-anchor="end" font-size="11.5" fill="#334155">${t.toFixed(1)}</text>`;
    });
    budgets.forEach((b, idx) => {
      const x = sx(b);
      svg1 += `<line x1="${x}" y1="${M.t}" x2="${x}" y2="${M.t + ph}" stroke="#f1f5f9" stroke-width="1"/>`;
      if (idx % 2 === 0 || idx === budgets.length - 1) {
        svg1 += `<text x="${x}" y="${M.t + ph + 16}" text-anchor="middle" font-size="11" fill="#334155">${b.toLocaleString()}</text>`;
      }
    });
    svg1 += `<line x1="${M.l}" y1="${M.t}" x2="${M.l}" y2="${M.t + ph}" stroke="#334155" stroke-width="1.1"/>`;
    svg1 += `<line x1="${M.l}" y1="${M.t + ph}" x2="${W - M.r}" y2="${M.t + ph}" stroke="#334155" stroke-width="1.1"/>`;
    svg1 += `<text x="${M.l + pw / 2}" y="${H - 6}" text-anchor="middle" font-size="12" font-weight="600" fill="#334155">Prediction budget per experiment</text>`;
    svg1 += `<text x="15" y="${M.t + ph / 2}" text-anchor="middle" font-size="12" font-weight="600" fill="#334155" transform="rotate(-90 15 ${M.t + ph / 2})">Mean recall of responsive genes</text>`;

    predictors.forEach((p) => {
      const col = state.colors[p.predictor];
      const mk = state.markers[p.predictor];
      const pts = p.recovery.filter((r) => r.mean_recall !== null);
      if (!pts.length) return;
      const d = pts.map((pt, i) => `${i === 0 ? "M" : "L"}${sx(pt.budget).toFixed(1)},${sy(pt.mean_recall).toFixed(1)}`).join(" ");
      svg1 += `<path d="${d}" fill="none" stroke="${col}" stroke-width="2.2"/>`;
      pts.forEach((pt) => {
        const tip = escapeHtml(`<strong>${p.name}</strong><br>Budget: ${pt.budget.toLocaleString()}<br>Mean recall: ${(pt.mean_recall * 100).toFixed(1)}%`);
        svg1 += drawMarker(mk, sx(pt.budget), sy(pt.mean_recall), 4.6, col, "#1f2937", 0.7, `class="tip-target" data-tip="${tip}"`);
      });
    });
    svg1 += `</svg>`;
    document.getElementById("plot-recovery-curve").innerHTML = svg1;

    // Right: Best precision at 50% recall (log y-axis)
    const rows = state.data.best_precision_at_50 || [];
    const byId = Object.fromEntries(predictors.map((p) => [p.predictor, p]));
    const vals = rows.map((r) => r.precision_over_random).filter((v) => v > 0);
    const minY = Math.min(0.8, vals.length ? Math.min(...vals) * 0.9 : 0.8);
    const maxY = Math.max(30, vals.length ? Math.max(...vals) * 1.15 : 30);
    const lMin = Math.log10(minY), lMax = Math.log10(maxY);
    const syLog = (v) => M.t + ph - ((Math.log10(v) - lMin) / (lMax - lMin)) * ph;
    const sxIdx = (i) => M.l + ((i + 0.5) / Math.max(1, rows.length)) * pw;

    let svg2 = `<svg viewBox="0 0 ${W} ${H}" role="img" aria-label="Best precision at 50% recall">`;
    [1, 2, 5, 10, 20].forEach((t) => {
      if (t >= minY && t <= maxY) {
        const y = syLog(t);
        svg2 += `<line x1="${M.l}" y1="${y}" x2="${W - M.r}" y2="${y}" stroke="#e2e8f0" stroke-width="1"/>`;
        svg2 += `<text x="${M.l - 8}" y="${y + 4}" text-anchor="end" font-size="11.5" fill="#334155">${t}</text>`;
      }
    });
    const y1 = syLog(1.0);
    svg2 += `<line x1="${M.l}" y1="${y1}" x2="${W - M.r}" y2="${y1}" stroke="#1f2937" stroke-width="1.1" stroke-dasharray="4 3"/>`;
    svg2 += `<line x1="${M.l}" y1="${M.t}" x2="${M.l}" y2="${M.t + ph}" stroke="#334155" stroke-width="1.1"/>`;
    svg2 += `<line x1="${M.l}" y1="${M.t + ph}" x2="${W - M.r}" y2="${M.t + ph}" stroke="#334155" stroke-width="1.1"/>`;
    svg2 += `<text x="${M.l + pw / 2}" y="${H - 12}" text-anchor="middle" font-size="12" font-weight="600" fill="#334155">Experiments (ranked by best precision / random)</text>`;
    svg2 += `<text x="15" y="${M.t + ph / 2}" text-anchor="middle" font-size="12" font-weight="600" fill="#334155" transform="rotate(-90 15 ${M.t + ph / 2})">Best precision / random</text>`;

    rows.forEach((r, idx) => {
      const col = state.colors[r.predictor] || "#334155";
      const mk = state.markers[r.predictor] || "circle";
      const pname = byId[r.predictor]?.name || r.predictor;
      const tip = escapeHtml(
        `<strong>${pname}</strong><br>${r.experiment_id}<br>Precision / random: ${r.precision_over_random.toFixed(2)}×<br>Precision: ${(r.precision_at_50_recall * 100).toFixed(1)}% (FP/TP: ${r.false_positives_per_true_positive.toFixed(1)})`
      );
      svg2 += drawMarker(mk, sxIdx(idx), syLog(Math.max(minY, r.precision_over_random)), 5.0, col, "#1f2937", 0.75, `class="tip-target" data-tip="${tip}"`);
    });
    svg2 += `</svg>`;
    document.getElementById("plot-best-precision").innerHTML = svg2;
  }

  function wireTooltips() {
    document.querySelectorAll(".tip-target").forEach((el) => {
      el.addEventListener("mousemove", (evt) => showTip(evt, el.getAttribute("data-tip")));
      el.addEventListener("mouseleave", hideTip);
    });
  }

  function wireControls() {
    document.querySelectorAll("#type-toggle button").forEach((btn) => {
      btn.addEventListener("click", () => {
        document.querySelectorAll("#type-toggle button").forEach((b) => b.classList.remove("active"));
        btn.classList.add("active");
        state.typeFilter = btn.dataset.type;
        renderTable();
      });
    });

    document.querySelectorAll("#leaderboard-table th.sortable").forEach((th) => {
      th.addEventListener("click", () => {
        const key = th.dataset.sort;
        if (state.sortKey === key) {
          state.sortDir = state.sortDir === "desc" ? "asc" : "desc";
        } else {
          state.sortKey = key;
          state.sortDir = key === "name" ? "asc" : "desc";
        }
        renderTable();
      });
    });
  }

  async function init() {
    try {
      const resp = await fetch("data/leaderboard_site.json", { cache: "no-store" });
      if (!resp.ok) throw new Error(`HTTP ${resp.status}`);
      state.data = await resp.json();
      assignVisuals(state.data.predictors);
      renderStats();
      renderTable();
      renderLegends();
      renderBoxPlot("plot-auroc", "auroc_d05", "AUROC");
      renderBoxPlot("plot-spearman", "spearman_shrunk", "Spearman ρ");
      renderBoxPlot("plot-decoys", "spearman_above_decoys_shrunk", "Spearman ρ above decoys", true);
      renderWinsPlot();
      renderCoveragePlots();
      renderRecoveryPlots();
      wireTooltips();
      wireControls();
    } catch (err) {
      document.getElementById("leaderboard-body").innerHTML =
        `<tr><td colspan="9" style="color:#b91c1c;padding:20px;">Failed to load leaderboard data: ${escapeHtml(err.message)}</td></tr>`;
    }
  }

  init();
})();
