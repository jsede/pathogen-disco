(function () {
  "use strict";

  function el(tag, className, text) {
    var node = document.createElement(tag);
    if (className) {
      node.className = className;
    }
    if (text !== undefined && text !== null) {
      node.textContent = String(text);
    }
    return node;
  }

  function clearNode(node) {
    while (node.firstChild) {
      node.removeChild(node.firstChild);
    }
  }

  function safeSpreadsheetCell(val) {
    var s = val === null || val === undefined ? "" : String(val);
    return /^[=+\-@\t\r]/.test(s) ? "'" + s : s;
  }

  function csvQuote(val) {
    var s = safeSpreadsheetCell(val);
    if (/[",\r\n]/.test(s)) {
      return '"' + s.replace(/"/g, '""') + '"';
    }
    return s;
  }

  function tsvClean(val) {
    return safeSpreadsheetCell(val).replace(/[\t\r\n]+/g, " ");
  }

  function downloadText(filename, mime, content) {
    var blob = new Blob([content], { type: mime });
    var url = URL.createObjectURL(blob);
    var a = document.createElement("a");
    a.href = url;
    a.download = filename;
    document.body.appendChild(a);
    a.click();
    document.body.removeChild(a);
    setTimeout(function () {
      URL.revokeObjectURL(url);
    }, 1000);
  }

  function fmtNum(val, digits) {
    if (val === null || val === undefined || !isFinite(val)) {
      return "-";
    }
    return Number(val).toFixed(digits === undefined ? 2 : digits);
  }

  function fmtInt(val) {
    if (val === null || val === undefined || !isFinite(val)) {
      return "-";
    }
    return Number(val).toLocaleString("en-US");
  }

  function statusCodeMeta(sc) {
    if (sc === 0) return { code: "ASM", label: "Clean Assembled", q: false };
    if (sc === 1) return { code: "UNASM", label: "Clean Unassembled", q: false };
    if (sc === 2) return { code: "MIX", label: "Clean Mixed", q: false };
    if (sc === 3) return { code: "KIT", label: "Quarantined Kitome", q: true };
    if (sc === 4) return { code: "HOP", label: "Quarantined Index-Hop", q: true };
    return { code: "QUAR", label: "Quarantined Other", q: true };
  }

  function taxonRefId(t) {
    if (!t) return "";
    if (t.tid !== null && t.tid !== undefined && t.tid !== "") {
      return String(t.tid);
    }
    if (t.key !== null && t.key !== undefined && String(t.key) !== "") {
      return String(t.key);
    }
    return "";
  }

  function buildSampleTaxonHref(htmlFile, t) {
    var ref = taxonRefId(t);
    return "./" + htmlFile + (ref ? "#taxon=" + encodeURIComponent(ref) : "");
  }

  function heatColor(rpm, sc) {
    var intensity = Math.min(1.0, Math.log10((rpm || 0) + 1) / 4.5);
    if (sc >= 3) {
      var alphaQ = (0.15 + 0.55 * intensity).toFixed(2);
      return { bg: "rgba(220, 38, 38, " + alphaQ + ")", fg: intensity > 0.7 ? "#ffffff" : "#7f1d1d" };
    }
    if (sc === 1) {
      var alphaU = (0.12 + 0.55 * intensity).toFixed(2);
      return { bg: "rgba(37, 99, 235, " + alphaU + ")", fg: intensity > 0.7 ? "#ffffff" : "#1e3a8a" };
    }
    var alphaC = (0.12 + 0.72 * intensity).toFixed(2);
    return { bg: "rgba(15, 118, 110, " + alphaC + ")", fg: intensity > 0.55 ? "#ffffff" : "#064e3b" };
  }

  function initCohortReport() {
    var dataEl = document.getElementById("pd-cohort-data");
    if (!dataEl) {
      return;
    }
    var data = JSON.parse(dataEl.textContent || "{}");
    var samples = data.samples || [];
    var taxa = data.taxa || [];
    var matrix = data.matrix || [];
    var events = data.events || {};
    var batch = data.batch || {};

    var state = {
      search: "",
      mode: "",
      ctrl: "",
      qcOnly: false,
      sorts: [{ key: "sid", dir: 1 }],
      hmMinRpm: 0,
      hmKg: "",
      hmQuar: "all",
      hmLongForm: samples.length > 40
    };

    // Build cell lookup map: "sIdx:tIdx" -> entry
    var cellMap = {};
    matrix.forEach(function (m) {
      cellMap[m[0] + ":" + m[1]] = {
        sIdx: m[0],
        tIdx: m[1],
        rpm: m[2],
        rd: m[3],
        sc: m[4],
        dIdx: m[5],
        nr: m[6],
        lr: m[7]
      };
    });

    // Order sample indices with NTCs pinned left, then PosCtrl, then samples
    var pinnedSampleIndices = samples
      .map(function (s, idx) {
        return { s: s, idx: idx };
      })
      .sort(function (a, b) {
        var ar = a.s.ntc ? 0 : a.s.pos ? 1 : 2;
        var br = b.s.ntc ? 0 : b.s.pos ? 1 : 2;
        if (ar !== br) return ar - br;
        return (a.s.sid || "").localeCompare(b.s.sid || "");
      })
      .map(function (item) {
        return item.idx;
      });

    var matrixWrap = document.getElementById("pd-cohort-matrix");
    var heatmapWrap = document.getElementById("pd-cohort-heatmap");
    var controlsWrap = document.getElementById("pd-cohort-controls");

    function sampleSortVal(s, key) {
      if (key === "sid") return (s.sid || "").toLowerCase();
      if (key === "mode") return (s.mode || "") + "/" + (s.inp || "");
      if (key === "lane") return (s.lane || "") + (s.i7 || "");
      if (key === "raw") return s.raw || 0;
      if (key === "nonhost") return s.nonhost || 0;
      if (key === "nonrrna") return s.nonrrna === null ? -1 : s.nonrrna;
      if (key === "rrna_pct") return s.rrna_pct === null ? -1 : s.rrna_pct;
      if (key === "hrpm") return s.hrpm || 0;
      if (key === "n_path") return s.n_path || 0;
      if (key === "n_vir") return s.n_vir || 0;
      if (key === "n_quar") return s.n_quar || 0;
      if (key === "ccn") return s.ccn ? 1 : 0;
      return 0;
    }

    function getFilteredSamples() {
      var q = state.search.trim().toLowerCase();
      var list = samples.filter(function (s) {
        if (state.mode && s.mode !== state.mode) return false;
        if (state.ctrl === "ntc" && !s.ntc) return false;
        if (state.ctrl === "sample" && (s.ntc || s.pos)) return false;
        if (state.qcOnly && s.ccn && (!s.flags || s.flags.length === 0)) return false;
        if (q) {
          var hay = [s.sid, s.lane, s.i7, s.i5, s.coi_n, (s.flags || []).join(" ")]
            .join(" ")
            .toLowerCase();
          if (hay.indexOf(q) === -1) return false;
        }
        return true;
      });
      list.sort(function (a, b) {
        for (var i = 0; i < state.sorts.length; i += 1) {
          var st = state.sorts[i];
          var av = sampleSortVal(a, st.key);
          var bv = sampleSortVal(b, st.key);
          if (av < bv) return -1 * st.dir;
          if (av > bv) return 1 * st.dir;
        }
        return 0;
      });
      return list;
    }

    function exportCohortDelimited(delim, ext) {
      var rows = getFilteredSamples();
      var headers = [
        "sample_id",
        "batch_id",
        "mode",
        "input_type",
        "specimen_class",
        "is_negative_control",
        "flowcell_lane",
        "i7_index",
        "i5_index",
        "status",
        "raw_read_pairs",
        "nonhost_read_pairs",
        "effective_nonrrna_read_pairs",
        "rrna_total_pct",
        "human_handler_reads_rpm",
        "coi_status",
        "host_coi_top_name",
        "host_coi_concordant",
        "called_sex",
        "sex_concordant",
        "n_contigs",
        "n_clean_calls",
        "n_pathogen_calls",
        "n_viral_calls",
        "n_tier1_alerts",
        "n_quarantined_calls",
        "cert_passed",
        "qc_flags",
        "sample_report_html"
      ];
      var lines = [headers.join(delim)];
      rows.forEach(function (s) {
        var vals = [
          s.sid,
          s.bid,
          s.mode,
          s.inp,
          s.spec,
          s.ntc,
          s.lane || "",
          s.i7 || "",
          s.i5 || "",
          s.stat,
          s.raw === null ? "" : s.raw,
          s.nonhost === null ? "" : s.nonhost,
          s.nonrrna === null ? "" : s.nonrrna,
          fmtNum(s.rrna_pct, 2),
          fmtNum(s.hrpm, 2),
          s.coi_s,
          s.coi_n || "",
          s.coi_c === null ? "" : s.coi_c,
          s.csex,
          s.sex_c === null ? "" : s.sex_c,
          s.n_ctg,
          s.n_clean,
          s.n_path,
          s.n_vir,
          s.n_t1,
          s.n_quar,
          s.ccn,
          (s.flags || []).join("; "),
          s.html
        ];
        lines.push(vals.map(delim === "," ? csvQuote : tsvClean).join(delim));
      });
      var bid = (batch.bid || "cohort").replace(/[^A-Za-z0-9._-]/g, "_");
      downloadText(
        bid + "_cohort_qc." + ext,
        delim === "," ? "text/csv;charset=utf-8" : "text/tab-separated-values;charset=utf-8",
        lines.join("\n") + "\n"
      );
    }

    function renderMatrix() {
      if (!matrixWrap) {
        return;
      }
      clearNode(matrixWrap);

      var bar = el("div", "pd-toolbar");
      var fSearch = el("label", "pd-field pd-field-search");
      fSearch.appendChild(el("span", "", "Filter Samples (ID, Lane, Index, COI Host, Flags)"));
      var inp = el("input", "");
      inp.type = "search";
      inp.value = state.search;
      inp.placeholder = "Search samples...";
      inp.addEventListener("input", function () {
        state.search = inp.value;
        renderMatrixRows();
      });
      fSearch.appendChild(inp);
      bar.appendChild(fSearch);

      var fCtrl = el("label", "pd-field");
      fCtrl.appendChild(el("span", "", "Sample Type"));
      var cSel = el("select", "");
      [
        ["", "All"],
        ["sample", "Biological Samples"],
        ["ntc", "NTC Controls"]
      ].forEach(function (p) {
        var o = el("option", "", p[1]);
        o.value = p[0];
        cSel.appendChild(o);
      });
      cSel.value = state.ctrl;
      cSel.addEventListener("change", function () {
        state.ctrl = cSel.value;
        renderMatrixRows();
      });
      fCtrl.appendChild(cSel);
      bar.appendChild(fCtrl);

      var fQc = el("label", "pd-field");
      fQc.appendChild(el("span", "", "QC Alerts"));
      var qChk = el("input", "");
      qChk.type = "checkbox";
      qChk.checked = state.qcOnly;
      qChk.addEventListener("change", function () {
        state.qcOnly = qChk.checked;
        renderMatrixRows();
      });
      fQc.appendChild(qChk);
      bar.appendChild(fQc);

      var bCsv = el("button", "pd-btn", "Export Cohort CSV");
      bCsv.type = "button";
      bCsv.addEventListener("click", function () {
        exportCohortDelimited(",", "csv");
      });
      bar.appendChild(bCsv);

      var bTsv = el("button", "pd-btn", "Export Cohort TSV");
      bTsv.type = "button";
      bTsv.addEventListener("click", function () {
        exportCohortDelimited("\t", "tsv");
      });
      bar.appendChild(bTsv);

      matrixWrap.appendChild(bar);
      var tblSlot = el("div", "pd-table-wrap");
      matrixWrap.appendChild(tblSlot);

      function renderMatrixRows() {
        clearNode(tblSlot);
        var list = getFilteredSamples();
        var tbl = el("table", "");
        var thead = el("thead", "");
        var hTr = el("tr", "");
        var cols = [
          { key: "sid", label: "Sample ID" },
          { key: "mode", label: "Mode / Input" },
          { key: "lane", label: "Lane / Indices" },
          { key: "raw", label: "Raw Pairs" },
          { key: "nonhost", label: "Non-Host" },
          { key: "nonrrna", label: "Non-rRNA" },
          { key: "rrna_pct", label: "rRNA %" },
          { key: "hrpm", label: "Handler RPM" },
          { key: null, label: "COI / Sex" },
          { key: "n_vir", label: "Viruses" },
          { key: "n_path", label: "Pathogens" },
          { key: "n_quar", label: "Quarantined" },
          { key: "ccn", label: "Cert / QC Flags" }
        ];
        cols.forEach(function (col) {
          var th = el("th", col.key ? "pd-sort" : "");
          var ind = "";
          if (col.key) {
            for (var sIdx = 0; sIdx < state.sorts.length; sIdx += 1) {
              if (state.sorts[sIdx].key === col.key) {
                ind = state.sorts[sIdx].dir > 0 ? " ▲" : " ▼";
                break;
              }
            }
            th.addEventListener("click", function (ev) {
              var existingIdx = -1;
              for (var sIdx2 = 0; sIdx2 < state.sorts.length; sIdx2 += 1) {
                if (state.sorts[sIdx2].key === col.key) {
                  existingIdx = sIdx2;
                  break;
                }
              }
              var defaultDir = col.key === "sid" ? 1 : -1;
              if (!ev.shiftKey) {
                if (existingIdx === 0) {
                  state.sorts[0].dir *= -1;
                } else {
                  state.sorts = [{ key: col.key, dir: defaultDir }];
                }
              } else if (existingIdx !== -1) {
                state.sorts[existingIdx].dir *= -1;
              } else {
                state.sorts.push({ key: col.key, dir: defaultDir });
              }
              renderMatrixRows();
            });
          }
          th.textContent = col.label + ind;
          hTr.appendChild(th);
        });
        thead.appendChild(hTr);
        tbl.appendChild(thead);

        var tbody = el("tbody", "");
        list.forEach(function (s) {
          var tr = el("tr", "pd-row-hover");
          var tdSid = el("td", "");
          var a = el("a", "", s.sid);
          a.href = "./" + s.html;
          tdSid.appendChild(a);
          if (s.ntc) {
            tdSid.appendChild(document.createTextNode(" "));
            tdSid.appendChild(el("span", "pd-pill pd-pill-ntc", "NTC"));
          } else if (s.pos) {
            tdSid.appendChild(document.createTextNode(" "));
            tdSid.appendChild(el("span", "pd-pill", "POS"));
          }
          tdSid.appendChild(el("div", "muted", s.stat));
          tr.appendChild(tdSid);

          tr.appendChild(el("td", "", (s.mode || "-") + " / " + (s.inp || "-")));
          var laneStr = [s.lane, s.i7, s.i5].filter(Boolean).join(" / ") || "-";
          tr.appendChild(el("td", "", laneStr));
          tr.appendChild(el("td", "", fmtInt(s.raw)));
          tr.appendChild(el("td", "", fmtInt(s.nonhost)));
          tr.appendChild(el("td", "", fmtInt(s.nonrrna)));
          tr.appendChild(el("td", "", fmtNum(s.rrna_pct, 1) + (s.rrna_pct !== null ? "%" : "")));
          tr.appendChild(el("td", "", fmtNum(s.hrpm, 1)));

          var tdCoi = el("td", "");
          tdCoi.appendChild(el("div", "", (s.coi_n || s.coi_s || "-") + (s.coi_f ? " (" + fmtNum(s.coi_f, 2) + ")" : "")));
          var sexConc = s.sex_c === null || s.sex_c === undefined ? "N/A" : String(s.sex_c);
          tdCoi.appendChild(el("div", "muted", "Sex: " + (s.csex || "-") + " (concordant: " + sexConc + ")"));
          tr.appendChild(tdCoi);

          tr.appendChild(el("td", "", fmtInt(s.n_vir)));
          tr.appendChild(el("td", "", fmtInt(s.n_path) + (s.n_t1 > 0 ? " (T1:" + s.n_t1 + ")" : "")));
          tr.appendChild(el("td", "", fmtInt(s.n_quar)));

          var tdQc = el("td", "");
          tdQc.appendChild(
            el("span", s.ccn ? "badge badge-high" : "badge badge-warn", s.ccn ? "CERT_OK" : "WITHHELD")
          );
          if (s.flags && s.flags.length > 0) {
            tdQc.appendChild(el("div", "muted", s.flags.join("; ")));
          }
          tr.appendChild(tdQc);
          tbody.appendChild(tr);
        });
        tbl.appendChild(tbody);
        tblSlot.appendChild(tbl);
      }

      renderMatrixRows();
    }

    function renderHeatmap() {
      if (!heatmapWrap) {
        return;
      }
      clearNode(heatmapWrap);

      if (taxa.length === 0 || matrix.length === 0) {
        heatmapWrap.appendChild(
          el("p", "empty-note", "No viral, Tier-1, curated pathogen, or contamination taxa recorded across this cohort.")
        );
        return;
      }

      var bar = el("div", "pd-toolbar");
      var fKg = el("label", "pd-field");
      fKg.appendChild(el("span", "", "Kingdom"));
      var kgSel = el("select", "");
      [
        ["", "All Viral & Pathogen Taxa"],
        ["viruses", "Viruses Only"],
        ["non_viral", "Curated / Actionable Non-Viral"]
      ].forEach(function (p) {
        var o = el("option", "", p[1]);
        o.value = p[0];
        kgSel.appendChild(o);
      });
      kgSel.value = state.hmKg;
      kgSel.addEventListener("change", function () {
        state.hmKg = kgSel.value;
        renderHeatmapBody();
      });
      fKg.appendChild(kgSel);
      bar.appendChild(fKg);

      var fQ = el("label", "pd-field");
      fQ.appendChild(el("span", "", "Call Filter"));
      var qSel = el("select", "");
      [
        ["all", "Clean + Quarantined"],
        ["clean", "Clean Calls Only"],
        ["quar", "Quarantined Only"]
      ].forEach(function (p) {
        var o = el("option", "", p[1]);
        o.value = p[0];
        qSel.appendChild(o);
      });
      qSel.value = state.hmQuar;
      qSel.addEventListener("change", function () {
        state.hmQuar = qSel.value;
        renderHeatmapBody();
      });
      fQ.appendChild(qSel);
      bar.appendChild(fQ);

      var fRpm = el("label", "pd-field pd-field-num");
      fRpm.appendChild(el("span", "", "Min RPM"));
      var rpmIn = el("input", "");
      rpmIn.type = "number";
      rpmIn.min = "0";
      rpmIn.step = "any";
      rpmIn.value = String(state.hmMinRpm);
      rpmIn.addEventListener("input", function () {
        var v = parseFloat(rpmIn.value);
        state.hmMinRpm = isFinite(v) && v > 0 ? v : 0;
        renderHeatmapBody();
      });
      fRpm.appendChild(rpmIn);
      bar.appendChild(fRpm);

      var toggleBtn = el(
        "button",
        "pd-btn",
        state.hmLongForm ? "Switch to Matrix Grid" : "Switch to Long-Form Table"
      );
      toggleBtn.type = "button";
      toggleBtn.addEventListener("click", function () {
        state.hmLongForm = !state.hmLongForm;
        toggleBtn.textContent = state.hmLongForm ? "Switch to Matrix Grid" : "Switch to Long-Form Table";
        renderHeatmapBody();
      });
      bar.appendChild(toggleBtn);
      heatmapWrap.appendChild(bar);

      var bodySlot = el("div", "pd-table-wrap");
      heatmapWrap.appendChild(bodySlot);

      function filterTaxaIndices() {
        var indices = [];
        for (var tIdx = 0; tIdx < taxa.length; tIdx += 1) {
          var t = taxa[tIdx];
          if (state.hmKg === "viruses" && t.kg !== "viruses") continue;
          if (state.hmKg === "non_viral" && t.kg === "viruses") continue;
          var hasVisibleCell = false;
          for (var i = 0; i < pinnedSampleIndices.length; i += 1) {
            var sIdx = pinnedSampleIndices[i];
            var cell = cellMap[sIdx + ":" + tIdx];
            if (!cell) continue;
            if ((cell.rpm || 0) < state.hmMinRpm) continue;
            if (state.hmQuar === "clean" && cell.sc >= 3) continue;
            if (state.hmQuar === "quar" && cell.sc < 3) continue;
            hasVisibleCell = true;
            break;
          }
          if (hasVisibleCell) {
            indices.push(tIdx);
          }
        }
        return indices;
      }

      function renderHeatmapBody() {
        clearNode(bodySlot);
        var visibleTaxa = filterTaxaIndices();
        if (visibleTaxa.length === 0) {
          bodySlot.appendChild(el("p", "empty-note", "No detections match heatmap filter thresholds."));
          return;
        }

        if (state.hmLongForm) {
          var lTbl = el("table", "");
          var lHead = el("thead", "");
          var lHtr = el("tr", "");
          ["Organism", "TaxID", "Kingdom", "Sample", "Status", "RPM", "Reads", "Donor / Ratio", "Inspect"].forEach(function (h) {
            lHtr.appendChild(el("th", "", h));
          });
          lHead.appendChild(lHtr);
          lTbl.appendChild(lHead);
          var lBody = el("tbody", "");
          visibleTaxa.forEach(function (tIdx) {
            var t = taxa[tIdx];
            pinnedSampleIndices.forEach(function (sIdx) {
              var cell = cellMap[sIdx + ":" + tIdx];
              if (!cell || (cell.rpm || 0) < state.hmMinRpm) return;
              if (state.hmQuar === "clean" && cell.sc >= 3) return;
              if (state.hmQuar === "quar" && cell.sc < 3) return;
              var s = samples[sIdx];
              var sm = statusCodeMeta(cell.sc);
              var tr = el("tr", "pd-row-hover");
              tr.appendChild(el("td", "", t.name));
              tr.appendChild(el("td", "", taxonRefId(t) || "-"));
              tr.appendChild(el("td", "", t.kg));
              tr.appendChild(el("td", "", s.sid + (s.ntc ? " [NTC]" : "")));
              tr.appendChild(el("td", "", sm.label));
              tr.appendChild(el("td", "", fmtNum(cell.rpm, 2)));
              tr.appendChild(el("td", "", fmtInt(cell.rd)));
              var donorInfo = [];
              if (cell.dIdx !== null && cell.dIdx !== undefined && samples[cell.dIdx]) {
                donorInfo.push("Donor: " + samples[cell.dIdx].sid);
              }
              if (cell.nr !== null && cell.nr !== undefined) {
                donorInfo.push("NTC-R: " + fmtNum(cell.nr, 2));
              }
              tr.appendChild(el("td", "", donorInfo.join(" | ") || "-"));
              var tdLink = el("td", "");
              var a = el("a", "", "Open Taxon");
              a.href = buildSampleTaxonHref(s.html, t);
              tdLink.appendChild(a);
              tr.appendChild(tdLink);
              lBody.appendChild(tr);
            });
          });
          lTbl.appendChild(lBody);
          bodySlot.appendChild(lTbl);
          return;
        }

        var mTbl = el("table", "pd-heatmap-table");
        var mHead = el("thead", "");
        var mHtr = el("tr", "");
        mHtr.appendChild(el("th", "", "Organism (TaxID)"));
        mHtr.appendChild(el("th", "", "Kingdom"));
        pinnedSampleIndices.forEach(function (sIdx) {
          var s = samples[sIdx];
          var th = el("th", s.ntc ? "pd-hm-ntc" : "");
          var a = el("a", "", s.sid + (s.ntc ? " [NTC]" : ""));
          a.href = "./" + s.html;
          th.appendChild(a);
          mHtr.appendChild(th);
        });
        mHead.appendChild(mHtr);
        mTbl.appendChild(mHead);

        var mBody = el("tbody", "");
        visibleTaxa.forEach(function (tIdx) {
          var t = taxa[tIdx];
          var tr = el("tr", "");
          var tdName = el("td", "");
          tdName.appendChild(el("strong", "", t.name));
          tdName.appendChild(el("div", "muted", "TaxID: " + (taxonRefId(t) || "-")));
          tr.appendChild(tdName);
          tr.appendChild(el("td", "", t.kg));

          pinnedSampleIndices.forEach(function (sIdx) {
            var s = samples[sIdx];
            var cell = cellMap[sIdx + ":" + tIdx];
            var td = el("td", "pd-hm-cell");
            if (
              !cell ||
              (cell.rpm || 0) < state.hmMinRpm ||
              (state.hmQuar === "clean" && cell.sc >= 3) ||
              (state.hmQuar === "quar" && cell.sc < 3)
            ) {
              td.textContent = "·";
              tr.appendChild(td);
              return;
            }
            var sm = statusCodeMeta(cell.sc);
            var col = heatColor(cell.rpm, cell.sc);
            td.style.backgroundColor = col.bg;
            td.style.color = col.fg;
            var link = el("a", "", fmtNum(cell.rpm, 1) + " [" + sm.code + "]");
            link.href = buildSampleTaxonHref(s.html, t);
            link.title =
              s.sid +
              " — " +
              t.name +
              " | " +
              sm.label +
              " | RPM: " +
              fmtNum(cell.rpm, 2) +
              " | Reads: " +
              fmtInt(cell.rd);
            td.appendChild(link);
            tr.appendChild(td);
          });
          mBody.appendChild(tr);
        });
        mTbl.appendChild(mBody);
        bodySlot.appendChild(mTbl);
      }

      renderHeatmapBody();
    }

    function renderControlsPanel() {
      if (!controlsWrap) {
        return;
      }
      clearNode(controlsWrap);
      var hops = events.index_hop || [];
      var kits = events.ntc_kitome || [];

      controlsWrap.appendChild(el("h3", "", "Cross-Sample Index-Hopping Events (" + hops.length + ")"));
      if (hops.length === 0) {
        controlsWrap.appendChild(el("p", "empty-note", "No index-hopping suspect events recorded."));
      } else {
        var hTbl = el("table", "");
        var hHead = el("thead", "");
        var hTr = el("tr", "");
        ["Donor Sample", "Victim Sample", "Organism", "Lane", "Shared Arm", "Victim RPM", "Lane Ratio"].forEach(function (h) {
          hTr.appendChild(el("th", "", h));
        });
        hHead.appendChild(hTr);
        hTbl.appendChild(hHead);
        var hBody = el("tbody", "");
        hops.forEach(function (ev) {
          var tr = el("tr", "");
          var t = taxa[ev.taxon_idx] || { name: ev.name || "-", tid: ev.tid, key: "" };
          tr.appendChild(el("td", "", ev.donor_sid || "-"));
          var tdVic = el("td", "");
          if (ev.victim_html) {
            var a = el("a", "", ev.victim_sid);
            a.href = buildSampleTaxonHref(ev.victim_html, t);
            tdVic.appendChild(a);
          } else {
            tdVic.textContent = ev.victim_sid || "-";
          }
          tr.appendChild(tdVic);
          tr.appendChild(el("td", "", t.name));
          tr.appendChild(el("td", "", ev.lane || "-"));
          tr.appendChild(el("td", "", ev.shared_arm || "-"));
          tr.appendChild(el("td", "", fmtNum(ev.victim_rpm, 2)));
          tr.appendChild(el("td", "", fmtNum(ev.lane_r, 3)));
          hBody.appendChild(tr);
        });
        hTbl.appendChild(hBody);
        controlsWrap.appendChild(hTbl);
      }

      controlsWrap.appendChild(el("h3", "", "NTC & Kitome Contamination Summary (" + kits.length + ")"));
      if (kits.length === 0) {
        controlsWrap.appendChild(el("p", "empty-note", "No NTC or kitome contamination events recorded."));
      } else {
        var kTbl = el("table", "");
        var kHead = el("thead", "");
        var kTr = el("tr", "");
        ["Organism", "TaxID", "Dominant Status", "NTC Max RPM", "Affected Samples", "NTC Ratio Range"].forEach(function (h) {
          kTr.appendChild(el("th", "", h));
        });
        kHead.appendChild(kTr);
        kTbl.appendChild(kHead);
        var kBody = el("tbody", "");
        kits.forEach(function (ev) {
          var tr = el("tr", "");
          var t = taxa[ev.taxon_idx] || { name: ev.name || "-", tid: ev.tid, key: "" };
          tr.appendChild(el("td", "", t.name));
          tr.appendChild(el("td", "", t.tid !== null && t.tid !== undefined ? t.tid : t.key || "-"));
          tr.appendChild(el("td", "", ev.status || "-"));
          tr.appendChild(el("td", "", fmtNum(ev.ntc_max_rpm, 2)));
          tr.appendChild(el("td", "", fmtInt(ev.n_affected)));
          var rRange =
            ev.min_ntc_r !== null && ev.min_ntc_r !== undefined
              ? fmtNum(ev.min_ntc_r, 2) + " – " + fmtNum(ev.max_ntc_r, 2)
              : "-";
          tr.appendChild(el("td", "", rRange));
          kBody.appendChild(tr);
        });
        kTbl.appendChild(kBody);
        controlsWrap.appendChild(kTbl);
      }
    }

    var printBtn = document.getElementById("pd-btn-print");
    if (printBtn) {
      printBtn.addEventListener("click", function () {
        window.print();
      });
    }

    renderMatrix();
    renderHeatmap();
    renderControlsPanel();
  }

  if (document.readyState === "loading") {
    document.addEventListener("DOMContentLoaded", initCohortReport);
  } else {
    initCohortReport();
  }
})();
