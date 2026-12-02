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

  function vocab(data, kind, idx) {
    var arr = data.vocab && data.vocab[kind];
    if (!arr || idx === null || idx === undefined || idx < 0 || idx >= arr.length) {
      return "";
    }
    return arr[idx];
  }

  function tierBadgeClass(ct) {
    if (
      ct === "CONFIRMED_PATHOGEN" ||
      ct === "CONFIRMED_VIRAL_DETECTION" ||
      ct === "CURATED_PATHOGEN"
    ) {
      return "badge badge-high";
    }
    if (
      ct === "PROBABLE_PATHOGEN" ||
      ct === "PROBABLE_VIRAL_CANDIDATE" ||
      ct === "DIVERGENT_VIRAL_CANDIDATE" ||
      ct === "PROBABLE_UNASSEMBLED"
    ) {
      return "badge badge-mod";
    }
    if (ct === "TRACE_ALERT_REVIEW" || ct === "POSSIBLE_KITOME_REVIEW") {
      return "badge badge-warn";
    }
    if (ct.indexOf("QUARANTINED") === 0 || ct.indexOf("REJECTED") === 0) {
      return "badge badge-crit";
    }
    return "badge";
  }

  function renderDomainBadge(domEntry) {
    var acc = domEntry[0] || "";
    var shortName = domEntry[1] || "";
    var desc = domEntry[2] || "";
    var label = shortName && shortName !== acc ? acc + " | " + shortName : acc;
    var badge = el("span", "pd-dom-badge", label);
    if (desc || shortName) {
      badge.title = desc ? acc + " — " + shortName + ": " + desc : acc + " — " + shortName;
    }
    return badge;
  }

  function callMatchesTab(call, tabIdx) {
    if (tabIdx === 4) {
      return true;
    }
    if (tabIdx === 0) {
      return call.tab === 0 || call._kg === "viruses";
    }
    if (tabIdx === 2) {
      return call.tab === 2 || !!call.unasm || !!call.t1;
    }
    return call.tab === tabIdx;
  }

  function initSampleReport() {
    var dataEl = document.getElementById("pd-data");
    if (!dataEl) {
      return;
    }
    var data = JSON.parse(dataEl.textContent || "{}");
    var calls = data.calls || [];
    var qcalls = data.qcalls || [];
    var domList = data.dom || [];
    var contigsMap = data.contigs || {};
    var meta = data.meta || {};
    var qc = data.qc || {};

    var ssrClean = document.getElementById("pd-ssr-clean");
    if (ssrClean) {
      ssrClean.style.display = "none";
    }
    var ssrQuar = document.getElementById("pd-ssr-quar");
    if (ssrQuar) {
      ssrQuar.style.display = "none";
    }

    var i;
    for (i = 0; i < calls.length; i += 1) {
      calls[i]._kg = vocab(data, "kg", calls[i].kg);
      calls[i]._ct = vocab(data, "ct", calls[i].ct);
      calls[i]._cf = vocab(data, "cf", calls[i].cf);
      calls[i]._eb = vocab(data, "eb", calls[i].eb);
      calls[i]._qs = vocab(data, "qs", calls[i].qs);
      calls[i]._as = vocab(data, "as", calls[i].as);
      calls[i]._rk = vocab(data, "rk", calls[i].rk);
      calls[i]._flags = (calls[i].tk || []).map(function (idx) {
        return vocab(data, "tk", idx);
      });
      calls[i]._domText = (calls[i].doms || [])
        .map(function (idx) {
          var d = domList[idx];
          return d ? d.join(" ") : "";
        })
        .join(" ")
        .toLowerCase();
      calls[i]._search = [
        calls[i].name,
        calls[i].tid,
        calls[i].ukey,
        calls[i].subg,
        calls[i].ictv,
        calls[i].racc,
        calls[i].rtit,
        calls[i]._kg,
        calls[i]._ct,
        calls[i]._eb,
        calls[i].nov,
        (calls[i].amr || []).join(" "),
        calls[i]._flags.join(" "),
        calls[i]._domText
      ]
        .filter(function (v) {
          return v !== null && v !== undefined && v !== "";
        })
        .join(" ")
        .toLowerCase();
    }

    for (i = 0; i < qcalls.length; i += 1) {
      qcalls[i]._kg = vocab(data, "kg", qcalls[i].kg);
      qcalls[i]._ct = vocab(data, "ct", qcalls[i].ct);
      qcalls[i]._cf = vocab(data, "cf", qcalls[i].cf);
      qcalls[i]._eb = vocab(data, "eb", qcalls[i].eb);
      qcalls[i]._qs = vocab(data, "qs", qcalls[i].qs);
      qcalls[i]._as = vocab(data, "as", qcalls[i].as);
      qcalls[i]._rk = vocab(data, "rk", qcalls[i].rk);
      qcalls[i]._flags = (qcalls[i].tk || []).map(function (idx) {
        return vocab(data, "tk", idx);
      });
    }

    // Populate Host COI species mini-table in Card 3
    var coiWrap = document.getElementById("pd-coi-table-wrap");
    if (coiWrap && qc.coi_tbl && qc.coi_tbl.length > 0) {
      var coiDetails = el("details", "pd-mini-details");
      var coiSum = el("summary", "", "COI Species Table (" + qc.coi_tbl.length + ")");
      coiDetails.appendChild(coiSum);
      var cTable = el("table", "");
      var cThead = el("thead", "");
      var cHeadTr = el("tr", "");
      ["Species", "TaxID", "Class", "Reads", "Frac", "Avg Cov", "Role"].forEach(function (h) {
        cHeadTr.appendChild(el("th", "", h));
      });
      cThead.appendChild(cHeadTr);
      cTable.appendChild(cThead);
      var cTbody = el("tbody", "");
      qc.coi_tbl.forEach(function (row) {
        var tr = el("tr", "");
        tr.appendChild(el("td", "", row[0]));
        tr.appendChild(el("td", "", row[1] === null ? "-" : row[1]));
        tr.appendChild(el("td", "", row[3] || row[2] || "-"));
        tr.appendChild(el("td", "", fmtInt(row[4])));
        tr.appendChild(el("td", "", fmtNum(row[5], 3)));
        tr.appendChild(el("td", "", fmtNum(row[6], 1) + "x"));
        var role = row[7] ? "Declared Host" : row[8] ? "Parasite/Vector" : "Other";
        tr.appendChild(el("td", "", role));
        cTbody.appendChild(tr);
      });
      cTable.appendChild(cTbody);
      coiDetails.appendChild(cTable);
      coiWrap.appendChild(coiDetails);
    }

    var state = {
      tab: 0,
      search: "",
      kg: "",
      ct: "",
      eb: "",
      nov: "",
      minNc: 0,
      minBp: 0,
      minRd: 0,
      minRpm: 0,
      sorts: [
        { key: "rap", dir: -1 },
        { key: "rpm", dir: -1 },
        { key: "rd", dir: -1 }
      ],
      expanded: {},
      highlightKey: null
    };

    var tabsEl = document.getElementById("pd-tabs");
    var toolbarEl = document.getElementById("pd-toolbar");
    var tableWrapEl = document.getElementById("pd-table-wrap");
    var auditWrapEl = document.getElementById("pd-audit-wrap");

    var tabDefs = [
      { idx: 0, label: "Viruses" },
      { idx: 1, label: "Curated & Actionable Non-Viral" },
      { idx: 2, label: "Trace Alerts & Unassembled Rescue" },
      { idx: 3, label: "Commensals, Diet & Background" },
      { idx: 4, label: "All Clean Calls" }
    ];

    function renderTabs() {
      if (!tabsEl) {
        return;
      }
      clearNode(tabsEl);
      tabDefs.forEach(function (td) {
        var count = calls.filter(function (c) {
          return callMatchesTab(c, td.idx);
        }).length;
        var btn = el(
          "button",
          "pd-tab-btn" + (state.tab === td.idx ? " active" : ""),
          td.label + " (" + count + ")"
        );
        btn.type = "button";
        btn.setAttribute("data-tab", String(td.idx));
        btn.addEventListener("click", function () {
          state.tab = td.idx;
          renderTabs();
          renderTable();
        });
        tabsEl.appendChild(btn);
      });
    }

    var searchInput, kgSel, ctSel, ebSel, novSel, minNcIn, minBpIn, minRdIn, minRpmIn;

    function uniqueSorted(arr) {
      var seen = {};
      var out = [];
      arr.forEach(function (v) {
        if (v && !seen[v]) {
          seen[v] = true;
          out.push(v);
        }
      });
      return out.sort();
    }

    function populateSelect(sel, allLabel, values) {
      clearNode(sel);
      var optAll = el("option", "", allLabel);
      optAll.value = "";
      sel.appendChild(optAll);
      values.forEach(function (v) {
        var opt = el("option", "", v);
        opt.value = v;
        sel.appendChild(opt);
      });
    }

    function resetFilters() {
      state.search = "";
      state.kg = "";
      state.ct = "";
      state.eb = "";
      state.nov = "";
      state.minNc = 0;
      state.minBp = 0;
      state.minRd = 0;
      state.minRpm = 0;
      if (searchInput) searchInput.value = "";
      if (kgSel) kgSel.value = "";
      if (ctSel) ctSel.value = "";
      if (ebSel) ebSel.value = "";
      if (novSel) novSel.value = "";
      if (minNcIn) minNcIn.value = "";
      if (minBpIn) minBpIn.value = "";
      if (minRdIn) minRdIn.value = "";
      if (minRpmIn) minRpmIn.value = "";
    }

    function getFilteredCalls() {
      var q = state.search.trim().toLowerCase();
      var list = calls.filter(function (c) {
        if (!callMatchesTab(c, state.tab)) return false;
        if (state.kg && c._kg !== state.kg) return false;
        if (state.ct && c._ct !== state.ct) return false;
        if (state.eb && c._eb !== state.eb) return false;
        if (state.nov === "novel" && !c.nov) return false;
        if (state.nov === "curated" && !c.cur) return false;
        if (state.nov === "tier1" && !c.t1) return false;
        if (state.minNc > 0 && (c.nc || 0) < state.minNc) return false;
        if (state.minBp > 0 && (c.bp || 0) < state.minBp) return false;
        if (state.minRd > 0 && (c.rd || 0) < state.minRd) return false;
        if (state.minRpm > 0 && (c.rpm || 0) < state.minRpm) return false;
        if (q && c._search.indexOf(q) === -1) return false;
        return true;
      });
      list.sort(function (a, b) {
        var idx;
        for (idx = 0; idx < state.sorts.length; idx += 1) {
          var s = state.sorts[idx];
          var av = sortValue(a, s.key);
          var bv = sortValue(b, s.key);
          if (av < bv) return -1 * s.dir;
          if (av > bv) return 1 * s.dir;
        }
        return (a.name || "").localeCompare(b.name || "");
      });
      return list;
    }

    function sortValue(c, key) {
      if (key === "name") return (c.name || "").toLowerCase();
      if (key === "tid") return c.tid === null || c.tid === undefined ? -1 : c.tid;
      if (key === "kg") return c._kg || "";
      if (key === "ct") return c._ct || "";
      if (key === "eb") return c._eb || "";
      if (key === "nc") return c.nc || 0;
      if (key === "bp") return c.bp || 0;
      if (key === "rd") return c.rd || 0;
      if (key === "rpm") return c.rpm || 0;
      if (key === "tpm") return c.tpm === null || c.tpm === undefined ? -1 : c.tpm;
      if (key === "brd") return c.brd === null || c.brd === undefined ? -1 : c.brd;
      if (key === "udom") return c.udom || 0;
      if (key === "rap") return c.rap ? 1 : 0;
      return 0;
    }

    function toggleSort(key, append) {
      var existingIdx = -1;
      for (var idx = 0; idx < state.sorts.length; idx += 1) {
        if (state.sorts[idx].key === key) {
          existingIdx = idx;
          break;
        }
      }
      var defaultDir = key === "name" || key === "kg" || key === "ct" || key === "eb" ? 1 : -1;
      if (!append) {
        if (existingIdx === 0) {
          state.sorts[0].dir *= -1;
        } else {
          state.sorts = [{ key: key, dir: defaultDir }];
        }
      } else {
        if (existingIdx !== -1) {
          state.sorts[existingIdx].dir *= -1;
        } else {
          state.sorts.push({ key: key, dir: defaultDir });
        }
      }
      renderTable();
    }

    function exportDelimited(delim, ext) {
      var rows = getFilteredCalls();
      var headers = [
        "sample_id",
        "scientific_name",
        "taxid_or_key",
        "rank",
        "subgenus",
        "kingdom_group",
        "call_tier",
        "confidence_tier",
        "evidence_basis",
        "assembly_status",
        "n_contigs",
        "total_assembled_bp",
        "total_reads_attributed",
        "rpm_total_reads",
        "tpm_nonhost_sum",
        "max_contig_coverage_breadth_pct",
        "total_unique_domains",
        "hallmark_domains",
        "amr_genes",
        "top_reference_accession",
        "top_reference_title",
        "flags"
      ];
      var lines = [headers.join(delim)];
      rows.forEach(function (c) {
        var domText = (c.doms || [])
          .map(function (idx) {
            var d = domList[idx];
            return d ? (d[1] ? d[0] + "|" + d[1] : d[0]) : "";
          })
          .filter(Boolean)
          .join("; ");
        var vals = [
          meta.sid || "",
          c.name || "",
          c.tid !== null && c.tid !== undefined ? c.tid : c.ukey || "",
          c._rk || "",
          c.subg || "",
          c._kg || "",
          c._ct || "",
          c._cf || "",
          c._eb || "",
          c._as || "",
          c.nc || 0,
          c.bp || 0,
          c.rd || 0,
          fmtNum(c.rpm, 2),
          fmtNum(c.tpm, 2),
          fmtNum(c.brd, 1),
          c.udom || 0,
          domText,
          (c.amr || []).join("; "),
          c.racc || "",
          c.rtit || "",
          (c._flags || []).join("; ")
        ];
        var formatted = vals.map(delim === "," ? csvQuote : tsvClean);
        lines.push(formatted.join(delim));
      });
      var stem = (meta.sid || "sample").replace(/[^A-Za-z0-9._-]/g, "_");
      downloadText(
        stem + "_filtered_calls." + ext,
        delim === "," ? "text/csv;charset=utf-8" : "text/tab-separated-values;charset=utf-8",
        lines.join("\n") + "\n"
      );
    }

    function renderToolbar() {
      if (!toolbarEl) {
        return;
      }
      clearNode(toolbarEl);

      var fSearch = el("label", "pd-field pd-field-search");
      fSearch.appendChild(el("span", "", "Search (Organism, TaxID, CDD Domain, Ref, AMR, Flags)"));
      searchInput = el("input", "");
      searchInput.type = "search";
      searchInput.placeholder = "e.g. Nobecovirus, RdRp, PV683364, 1928434...";
      searchInput.addEventListener("input", function () {
        state.search = searchInput.value;
        renderTable();
      });
      fSearch.appendChild(searchInput);
      toolbarEl.appendChild(fSearch);

      var fKg = el("label", "pd-field");
      fKg.appendChild(el("span", "", "Kingdom"));
      kgSel = el("select", "");
      populateSelect(
        kgSel,
        "All",
        uniqueSorted(
          calls.map(function (c) {
            return c._kg;
          })
        )
      );
      kgSel.addEventListener("change", function () {
        state.kg = kgSel.value;
        renderTable();
      });
      fKg.appendChild(kgSel);
      toolbarEl.appendChild(fKg);

      var fCt = el("label", "pd-field");
      fCt.appendChild(el("span", "", "Call Tier"));
      ctSel = el("select", "");
      populateSelect(
        ctSel,
        "All",
        uniqueSorted(
          calls.map(function (c) {
            return c._ct;
          })
        )
      );
      ctSel.addEventListener("change", function () {
        state.ct = ctSel.value;
        renderTable();
      });
      fCt.appendChild(ctSel);
      toolbarEl.appendChild(fCt);

      var fEb = el("label", "pd-field");
      fEb.appendChild(el("span", "", "Evidence Basis"));
      ebSel = el("select", "");
      populateSelect(
        ebSel,
        "All",
        uniqueSorted(
          calls.map(function (c) {
            return c._eb;
          })
        )
      );
      ebSel.addEventListener("change", function () {
        state.eb = ebSel.value;
        renderTable();
      });
      fEb.appendChild(ebSel);
      toolbarEl.appendChild(fEb);

      var fNov = el("label", "pd-field");
      fNov.appendChild(el("span", "", "Highlight Filter"));
      novSel = el("select", "");
      [
        ["", "All"],
        ["novel", "Novel / Divergent"],
        ["curated", "Curated Pathogens"],
        ["tier1", "Tier-1 Alerts"]
      ].forEach(function (pair) {
        var opt = el("option", "", pair[1]);
        opt.value = pair[0];
        novSel.appendChild(opt);
      });
      novSel.addEventListener("change", function () {
        state.nov = novSel.value;
        renderTable();
      });
      fNov.appendChild(novSel);
      toolbarEl.appendChild(fNov);

      function addNumInput(label, widthCls, onChange) {
        var wrap = el("label", "pd-field " + widthCls);
        wrap.appendChild(el("span", "", label));
        var inp = el("input", "");
        inp.type = "number";
        inp.min = "0";
        inp.step = "any";
        inp.placeholder = "0";
        inp.addEventListener("input", function () {
          var v = parseFloat(inp.value);
          onChange(isFinite(v) && v > 0 ? v : 0);
          renderTable();
        });
        wrap.appendChild(inp);
        toolbarEl.appendChild(wrap);
        return inp;
      }

      minNcIn = addNumInput("Min Contigs", "pd-field-num", function (v) {
        state.minNc = v;
      });
      minBpIn = addNumInput("Min bp", "pd-field-num", function (v) {
        state.minBp = v;
      });
      minRdIn = addNumInput("Min Reads", "pd-field-num", function (v) {
        state.minRd = v;
      });
      minRpmIn = addNumInput("Min RPM", "pd-field-num", function (v) {
        state.minRpm = v;
      });

      var btnReset = el("button", "pd-btn", "Reset");
      btnReset.type = "button";
      btnReset.addEventListener("click", function () {
        resetFilters();
        renderTable();
      });
      toolbarEl.appendChild(btnReset);

      var btnCsv = el("button", "pd-btn", "Export Filtered CSV");
      btnCsv.type = "button";
      btnCsv.addEventListener("click", function () {
        exportDelimited(",", "csv");
      });
      toolbarEl.appendChild(btnCsv);

      var btnTsv = el("button", "pd-btn", "Export Filtered TSV");
      btnTsv.type = "button";
      btnTsv.addEventListener("click", function () {
        exportDelimited("\t", "tsv");
      });
      toolbarEl.appendChild(btnTsv);
    }

    function renderDrillRow(call, isQuarantined) {
      var tr = el("tr", "pd-drill-row");
      var td = el("td", "");
      td.colSpan = isQuarantined ? 11 : 13;

      var strip = el("div", "pd-drill-strip");
      strip.appendChild(el("span", "badge", "Assembly: " + (call._as || "-")));
      if (call.subg) {
        strip.appendChild(el("span", "badge", "Subgenus: " + call.subg));
      }
      if (call.ictv) {
        strip.appendChild(el("span", "badge", "ICTV: " + call.ictv));
      }
      if (call.brd !== null && call.brd !== undefined) {
        strip.appendChild(el("span", "badge", "Max Contig Breadth: " + fmtNum(call.brd, 1) + "%"));
      }
      if (call.orfs) {
        strip.appendChild(el("span", "badge", "Distinct ORFs: " + call.orfs));
      }
      if (call.nov) {
        strip.appendChild(el("span", "badge badge-warn", "Novelty: " + call.nov));
      }
      if (call.ccf) {
        strip.appendChild(el("span", "badge", "Context: " + call.ccf));
      }
      td.appendChild(strip);

      if (call.racc || call.rtit) {
        var refP = el("div", "muted");
        refP.textContent =
          "Top Reference: " +
          [call.racc, call.rtit]
            .filter(function (x) {
              return !!x;
            })
            .join(" — ");
        td.appendChild(refP);
      }

      if ((call.doms && call.doms.length > 0) || (call.udom && call.udom > 0)) {
        var domHeader = el("div", "muted");
        domHeader.textContent =
          "Resolved CDD Functional Domains (" + (call.udom || call.doms.length) + " unique):";
        td.appendChild(domHeader);

        var domWrap = el("div", "pd-dom-list");
        var inlineLimit = 6;
        var domIndices = call.doms || [];
        domIndices.slice(0, inlineLimit).forEach(function (dIdx) {
          if (domList[dIdx]) {
            domWrap.appendChild(renderDomainBadge(domList[dIdx]));
          }
        });
        td.appendChild(domWrap);

        var extraCount = Math.max(0, (call.udom || 0) - Math.min(inlineLimit, domIndices.length));
        if (domIndices.length > inlineLimit || extraCount > 0) {
          var moreCount = Math.max(domIndices.length - inlineLimit, extraCount);
          var det = el("details", "pd-mini-details");
          det.appendChild(el("summary", "", "+" + moreCount + " more domains"));
          var extraWrap = el("div", "pd-dom-list");
          domIndices.slice(inlineLimit).forEach(function (dIdx) {
            if (domList[dIdx]) {
              extraWrap.appendChild(renderDomainBadge(domList[dIdx]));
            }
          });
          if ((call.udom || 0) > domIndices.length) {
            extraWrap.appendChild(
              el(
                "span",
                "muted",
                " (" +
                  (call.udom - domIndices.length) +
                  " additional domains recorded in consensus Parquet)"
              )
            );
          }
          det.appendChild(extraWrap);
          td.appendChild(det);
        }
      }

      var cKey = call.k + (isQuarantined ? "|Q" : "|C");
      var cList = contigsMap[cKey] || [];
      if (cList.length > 0) {
        var subTbl = el("table", "");
        var sHead = el("thead", "");
        var sHtr = el("tr", "");
        [
          "Contig ID",
          "Length (bp)",
          "Reads",
          "Depth",
          "Breadth %",
          "RPM",
          "NT Hit (bits/qcov/id)",
          "NR Hit (bits/qcov/id)",
          "Flags",
          "Top Domains"
        ].forEach(function (h) {
          sHtr.appendChild(el("th", "", h));
        });
        sHead.appendChild(sHtr);
        subTbl.appendChild(sHead);

        var sBody = el("tbody", "");
        cList.forEach(function (rec) {
          var rTr = el("tr", "");
          var cidLabel = rec.sp ? rec.cid + " (split from " + rec.sp + ")" : rec.cid;
          rTr.appendChild(el("td", "", cidLabel));
          rTr.appendChild(el("td", "", fmtInt(rec.len)));
          rTr.appendChild(el("td", "", fmtInt(rec.rd)));
          rTr.appendChild(el("td", "", fmtNum(rec.dep, 1)));
          rTr.appendChild(el("td", "", fmtNum(rec.brd, 1)));
          rTr.appendChild(el("td", "", fmtNum(rec.rpm, 2)));
          rTr.appendChild(
            el(
              "td",
              "",
              rec.nt
                ? fmtNum(rec.nt[0], 0) +
                    " / " +
                    fmtNum(rec.nt[1], 2) +
                    " / " +
                    fmtNum(rec.nt[2], 1) +
                    "% (" +
                    rec.nt[3] +
                    ")"
                : "-"
            )
          );
          rTr.appendChild(
            el(
              "td",
              "",
              rec.nr
                ? fmtNum(rec.nr[0], 0) +
                    " / " +
                    fmtNum(rec.nr[1], 2) +
                    " / " +
                    fmtNum(rec.nr[2], 1) +
                    "% (" +
                    rec.nr[4] +
                    ")"
                : "-"
            )
          );
          var cFlags = (rec.tk || [])
            .map(function (idx) {
              return vocab(data, "tk", idx);
            })
            .filter(Boolean);
          rTr.appendChild(el("td", "", cFlags.length ? cFlags.join("; ") : "-"));
          var dCell = el("td", "");
          var cDomWrap = el("div", "pd-dom-list");
          (rec.doms || []).slice(0, 6).forEach(function (dIdx) {
            if (domList[dIdx]) {
              cDomWrap.appendChild(renderDomainBadge(domList[dIdx]));
            }
          });
          if ((rec.doms || []).length > 6) {
            cDomWrap.appendChild(el("span", "muted", "+" + (rec.doms.length - 6) + " more"));
          }
          if (!rec.doms || rec.doms.length === 0) {
            cDomWrap.textContent = "-";
          }
          dCell.appendChild(cDomWrap);
          rTr.appendChild(dCell);
          sBody.appendChild(rTr);
        });
        subTbl.appendChild(sBody);
        td.appendChild(subTbl);

        if ((call.nc || 0) > cList.length && meta.ctg_pq) {
          var pqNote = el(
            "div",
            "muted",
            "Showing " +
              cList.length +
              " featured contigs of " +
              call.nc +
              " total; full contig table in " +
              meta.ctg_pq
          );
          td.appendChild(pqNote);
        }
      } else {
        td.appendChild(
          el(
            "div",
            "muted",
            call.ur > 0
              ? "Unassembled read-level detection (" +
                  fmtInt(call.ur) +
                  " verified read pairs; no assembled contigs embedded)."
              : "No contig-level records embedded for this taxon."
          )
        );
      }

      tr.appendChild(td);
      return tr;
    }

    function renderTable() {
      if (!tableWrapEl) {
        return;
      }
      clearNode(tableWrapEl);
      var rows = getFilteredCalls();

      if (rows.length === 0) {
        var emptyDiv = el("div", "empty-note");
        if (calls.length === 0) {
          emptyDiv.textContent = "No pathogens detected above actionable reporting thresholds.";
        } else if (state.tab === 0) {
          emptyDiv.textContent = "No viral calls match current filters in this sample.";
          var nonViralCount = calls.filter(function (c) {
            return callMatchesTab(c, 1);
          }).length;
          if (nonViralCount > 0) {
            var jumpBtn = el(
              "button",
              "pd-btn pd-btn-sm",
              "View Curated & Actionable Non-Viral (" + nonViralCount + ")"
            );
            jumpBtn.type = "button";
            jumpBtn.style.marginLeft = "10px";
            jumpBtn.addEventListener("click", function () {
              state.tab = 1;
              renderTabs();
              renderTable();
            });
            emptyDiv.appendChild(jumpBtn);
          }
        } else {
          emptyDiv.textContent = "No calls match the selected tab and filter criteria.";
        }
        tableWrapEl.appendChild(emptyDiv);
        return;
      }

      var tbl = el("table", "");
      var thead = el("thead", "");
      var hTr = el("tr", "");
      var cols = [
        { key: null, label: "" },
        { key: "name", label: "Organism & Top Reference" },
        { key: "tid", label: "TaxID / Key" },
        { key: "kg", label: "Kingdom" },
        { key: "ct", label: "Call Tier" },
        { key: "eb", label: "Evidence" },
        { key: "nc", label: "Contigs" },
        { key: "bp", label: "Assembled bp" },
        { key: "rd", label: "Reads" },
        { key: "rpm", label: "RPM" },
        { key: "tpm", label: "TPM" },
        { key: "udom", label: "Domains" },
        { key: null, label: "Flags / AMR" }
      ];
      cols.forEach(function (col) {
        var th = el("th", col.key ? "pd-sort" : "");
        var indicator = "";
        if (col.key) {
          for (var sIdx = 0; sIdx < state.sorts.length; sIdx += 1) {
            if (state.sorts[sIdx].key === col.key) {
              indicator = (state.sorts[sIdx].dir > 0 ? " ▲" : " ▼") + (sIdx > 0 ? String(sIdx + 1) : "");
              break;
            }
          }
          th.title = "Click to sort; Shift+Click for secondary sort";
          th.addEventListener("click", function (ev) {
            toggleSort(col.key, !!ev.shiftKey);
          });
        }
        th.textContent = col.label + indicator;
        hTr.appendChild(th);
      });
      thead.appendChild(hTr);
      tbl.appendChild(thead);

      var tbody = el("tbody", "");
      rows.forEach(function (call) {
        var rowCls = "pd-row-hover" + (state.highlightKey === call.k ? " pd-row-highlight" : "");
        var tr = el("tr", rowCls);
        tr.setAttribute("data-taxon-key", call.k);

        var tdExp = el("td", "");
        var isOpen = !!state.expanded[call.k];
        var btnExp = el("button", "pd-btn pd-btn-sm", isOpen ? "−" : "+");
        btnExp.type = "button";
        btnExp.title = "Toggle contig and CDD domain drill-down";
        btnExp.addEventListener("click", function () {
          state.expanded[call.k] = !state.expanded[call.k];
          renderTable();
        });
        tdExp.appendChild(btnExp);
        tr.appendChild(tdExp);

        var tdOrg = el("td", "");
        tdOrg.appendChild(el("strong", "", call.name));
        if (call.subg) {
          tdOrg.appendChild(el("div", "muted", "Subgenus: " + call.subg + " (" + (call._rk || "") + ")"));
        } else if (call._rk) {
          tdOrg.appendChild(el("div", "muted", "Rank: " + call._rk));
        }
        if (call.racc || call.rtit) {
          tdOrg.appendChild(
            el(
              "div",
              "muted",
              "Ref: " +
                [call.racc, call.rtit]
                  .filter(function (x) {
                    return !!x;
                  })
                  .join(" — ")
            )
          );
        }
        tr.appendChild(tdOrg);

        tr.appendChild(el("td", "", call.tid !== null && call.tid !== undefined ? call.tid : call.ukey || "UNRESOLVED"));
        tr.appendChild(el("td", "", call._kg || "-"));

        var tdCt = el("td", "");
        tdCt.appendChild(el("span", tierBadgeClass(call._ct || ""), call._ct || "-"));
        tr.appendChild(tdCt);

        tr.appendChild(el("td", "", call._eb || "-"));
        tr.appendChild(el("td", "", fmtInt(call.nc)));
        tr.appendChild(el("td", "", fmtInt(call.bp)));
        tr.appendChild(el("td", "", fmtInt(call.rd)));
        tr.appendChild(el("td", "", fmtNum(call.rpm, 2)));
        tr.appendChild(el("td", "", fmtNum(call.tpm, 2)));

        var tdDom = el("td", "");
        if (call.doms && call.doms.length > 0) {
          var dListWrap = el("div", "pd-dom-list");
          call.doms.slice(0, 3).forEach(function (dIdx) {
            if (domList[dIdx]) {
              dListWrap.appendChild(renderDomainBadge(domList[dIdx]));
            }
          });
          tdDom.appendChild(dListWrap);
          if ((call.udom || 0) > 3) {
            tdDom.appendChild(el("div", "muted", call.udom + " unique domains"));
          }
        } else if (call.udom > 0) {
          tdDom.appendChild(el("span", "muted", call.udom + " unique domains"));
        } else {
          tdDom.textContent = "-";
        }
        tr.appendChild(tdDom);

        var flagParts = [];
        if (call.amr && call.amr.length > 0) {
          flagParts.push("AMR: " + call.amr.join(", "));
        }
        if (call._flags && call._flags.length > 0) {
          flagParts.push(call._flags.join("; "));
        }
        tr.appendChild(el("td", "", flagParts.length ? flagParts.join(" | ") : "-"));

        tbody.appendChild(tr);

        if (isOpen) {
          tbody.appendChild(renderDrillRow(call, false));
        }
      });

      tbl.appendChild(tbody);
      tableWrapEl.appendChild(tbl);
    }

    function formatTaxidCell(tid, ukey) {
      if (tid !== null && tid !== undefined) {
        return String(tid);
      }
      if (ukey && String(ukey).toLowerCase().indexOf("chimeric") !== -1) {
        return "— (Chimera)";
      }
      return ukey || "—";
    }

    function matchesTaxonSpec(c, taxonSpec) {
      var specStr = String(taxonSpec);
      var bareSpec = specStr.indexOf("T:") === 0 ? specStr.slice(2) : specStr;
      return (
        c.k === specStr ||
        (c.tid !== null && c.tid !== undefined && (String(c.tid) === specStr || String(c.tid) === bareSpec)) ||
        (c.ukey && c.ukey === specStr)
      );
    }

    function renderAuditDrawer() {
      if (!auditWrapEl) {
        return;
      }
      clearNode(auditWrapEl);
      if (qcalls.length === 0) {
        auditWrapEl.appendChild(
          el("p", "empty-note", "No quarantined artifact or contamination calls recorded.")
        );
        return;
      }

      var qTbl = el("table", "");
      var qHead = el("thead", "");
      var qHtr = el("tr", "");
      [
        "",
        "Organism",
        "TaxID / Key",
        "Kingdom",
        "Quarantine Status",
        "Call Tier",
        "Donor Sample",
        "NTC Ratio",
        "Lane Ratio",
        "Reads",
        "RPM"
      ].forEach(function (h) {
        qHtr.appendChild(el("th", "", h));
      });
      qHead.appendChild(qHtr);
      qTbl.appendChild(qHead);

      var qBody = el("tbody", "");
      qcalls.forEach(function (qcItem) {
        var qKey = qcItem.k + "|Q";
        var qTr = el(
          "tr",
          "pd-row-hover" + (state.highlightKey === qKey ? " pd-row-highlight" : "")
        );
        qTr.setAttribute("data-taxon-key", qcItem.k);
        var qTdBtn = el("td", "");
        var qOpen = !!state.expanded[qKey];
        var qBtn = el("button", "pd-btn pd-btn-sm", qOpen ? "−" : "+");
        qBtn.type = "button";
        qBtn.addEventListener("click", function () {
          state.expanded[qKey] = !state.expanded[qKey];
          renderAuditDrawer();
        });
        qTdBtn.appendChild(qBtn);
        qTr.appendChild(qTdBtn);

        qTr.appendChild(el("td", "", qcItem.name));
        qTr.appendChild(el("td", "", formatTaxidCell(qcItem.tid, qcItem.ukey)));
        qTr.appendChild(el("td", "", qcItem._kg || "-"));
        qTr.appendChild(el("td", "", qcItem._qs || "-"));
        var qTdCt = el("td", "");
        qTdCt.appendChild(el("span", tierBadgeClass(qcItem._ct || ""), qcItem._ct || "-"));
        qTr.appendChild(qTdCt);
        qTr.appendChild(el("td", "", qcItem.donor || "-"));
        qTr.appendChild(el("td", "", fmtNum(qcItem.ntc_r, 2)));
        qTr.appendChild(el("td", "", fmtNum(qcItem.lane_r, 2)));
        qTr.appendChild(el("td", "", fmtInt(qcItem.rd)));
        qTr.appendChild(el("td", "", fmtNum(qcItem.rpm, 2)));
        qBody.appendChild(qTr);

        if (qOpen) {
          qBody.appendChild(renderDrillRow(qcItem, true));
        }
      });
      qTbl.appendChild(qBody);
      auditWrapEl.appendChild(qTbl);
    }

    function focusTaxon(taxonSpec) {
      if (!taxonSpec) {
        return;
      }
      var target = null;
      var iCall;
      for (iCall = 0; iCall < calls.length; iCall += 1) {
        if (matchesTaxonSpec(calls[iCall], taxonSpec)) {
          target = calls[iCall];
          break;
        }
      }
      if (target) {
        resetFilters();
        state.tab = target._kg === "viruses" ? 0 : target.tab;
        state.expanded[target.k] = true;
        state.highlightKey = target.k;
        renderTabs();
        renderTable();
        var rowEl = null;
        if (tableWrapEl && typeof tableWrapEl.querySelectorAll === "function") {
          var trs = tableWrapEl.querySelectorAll("tr[data-taxon-key]");
          for (var rIdx = 0; rIdx < trs.length; rIdx += 1) {
            if (trs[rIdx].getAttribute("data-taxon-key") === target.k) {
              rowEl = trs[rIdx];
              break;
            }
          }
        }
        if (rowEl && typeof rowEl.scrollIntoView === "function") {
          rowEl.scrollIntoView({ behavior: "smooth", block: "center" });
        }
        return;
      }

      var qTarget = null;
      for (iCall = 0; iCall < qcalls.length; iCall += 1) {
        if (matchesTaxonSpec(qcalls[iCall], taxonSpec)) {
          qTarget = qcalls[iCall];
          break;
        }
      }
      if (!qTarget) {
        return;
      }
      var auditDrawer =
        typeof document.querySelector === "function"
          ? document.querySelector("details.audit-drawer")
          : null;
      if (auditDrawer) {
        auditDrawer.open = true;
      }
      var qKey = qTarget.k + "|Q";
      state.expanded[qKey] = true;
      state.highlightKey = qKey;
      renderAuditDrawer();
      var qRowEl = null;
      if (auditWrapEl && typeof auditWrapEl.querySelectorAll === "function") {
        var qTrs = auditWrapEl.querySelectorAll("tr[data-taxon-key]");
        for (var qrIdx = 0; qrIdx < qTrs.length; qrIdx += 1) {
          if (qTrs[qrIdx].getAttribute("data-taxon-key") === qTarget.k) {
            qRowEl = qTrs[qrIdx];
            break;
          }
        }
      }
      if (qRowEl && typeof qRowEl.scrollIntoView === "function") {
        qRowEl.scrollIntoView({ behavior: "smooth", block: "center" });
      }
    }

    function handleHash() {
      var h = window.location.hash || "";
      var m = /^#taxon=(.+)$/.exec(h);
      if (m) {
        var decoded;
        try {
          decoded = decodeURIComponent(m[1]);
        } catch (_e) {
          return;
        }
        focusTaxon(decoded);
      }
    }

    // Wire Hero Spotlight buttons
    var heroBtns = document.querySelectorAll("[data-focus-taxon]");
    for (i = 0; i < heroBtns.length; i += 1) {
      (function (btn) {
        btn.addEventListener("click", function () {
          var key = btn.getAttribute("data-focus-taxon");
          focusTaxon(key);
        });
      })(heroBtns[i]);
    }

    var printBtn = document.getElementById("pd-btn-print");
    if (printBtn) {
      printBtn.addEventListener("click", function () {
        window.print();
      });
    }

    renderTabs();
    renderToolbar();
    renderTable();
    renderAuditDrawer();
    handleHash();
    window.addEventListener("hashchange", handleHash);
  }

  if (document.readyState === "loading") {
    document.addEventListener("DOMContentLoaded", initSampleReport);
  } else {
    initSampleReport();
  }
})();
