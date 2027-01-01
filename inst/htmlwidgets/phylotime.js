HTMLWidgets.widget({

  name: "phylotime",

  type: "output",

  factory: function(el, width, height) {
    var applyLayout = function() {};

    return {
      renderValue: function(x) {
        el.innerHTML = "";

        var treeData = x.tree_data;
        var pcaData = x.pca_data;
        var subjects = x.subjects;
        var samples = x.samples;
        var timeRange = x.time_range;
        var timeBreaks = x.time_breaks || null;
        var groups = x.groups;
        var palette = x.palette;
        var opts = x.opts;
        var colorMode = x.color_mode || null;
        var allSubjects = subjects;

        var groupNames = Object.keys(groups);
        var selectedSubjects = allSubjects.slice();

        // subject→color map for scatter-brush mode
        var subjectColorMap = null;
        // tracks whether the PCA brush has been used
        var pcaBrushed = false;

        // ─── Build DOM ───
        // Layout: left column = tree + PCA, right column = timesearcher
        var grid = document.createElement("div");
        grid.className = "phylotime-grid";
        el.appendChild(grid);

        // Left column: Tree cell (top)
        var treeCell = document.createElement("div");
        treeCell.className = "phylotime-grid-tree";
        grid.appendChild(treeCell);

        var hoverLabel = document.createElement("div");
        hoverLabel.className = "phylotime-hover-label";
        hoverLabel.innerHTML = "&nbsp;";
        treeCell.appendChild(hoverLabel);

        var phylobarDiv = document.createElement("div");
        phylobarDiv.className = "phylotime-tree";
        phylobarDiv.setAttribute("tabindex", "0");
        treeCell.appendChild(phylobarDiv);

        // Left column: PCA cell (bottom)
        var pcaCell = document.createElement("div");
        pcaCell.className = "phylotime-grid-pca";
        grid.appendChild(pcaCell);

        var pcaClearBtn = document.createElement("button");
        pcaClearBtn.textContent = "Clear brushes";
        pcaClearBtn.className = "phylotime-btn";
        pcaCell.appendChild(pcaClearBtn);

        var pcaContainer = document.createElement("div");
        pcaContainer.className = "phylotime-panel";
        pcaCell.appendChild(pcaContainer);

        var pcaSelected = document.createElement("div");
        pcaSelected.className = "phylotime-pca-info";
        pcaSelected.textContent = "(No samples selected)";
        pcaCell.appendChild(pcaSelected);

        // Right column: Timesearcher cell (full height)
        var tsCell = document.createElement("div");
        tsCell.className = "phylotime-grid-ts";
        grid.appendChild(tsCell);

        var tsStatus = document.createElement("div");
        tsStatus.className = "phylotime-ts-status";
        tsStatus.innerHTML = "Selected node: <em>(none)</em>";
        tsCell.appendChild(tsStatus);

        var tsContainer = document.createElement("div");
        tsContainer.className = "phylotime-panel phylotime-ts-container";
        tsCell.appendChild(tsContainer);

        // ─── State ───
        var selectedNodeValues = null, selectedNodeName = null;
        var hoveredValue = null, hoveredName = null, locked = false;
        var isTreeMode = colorMode === "tree";

        // ─── Timesearcher ───
        var tsChart = phylotime.create_abundance_timesearcher({
          container: tsContainer,
          samples: samples,
          timeRange: timeRange,
          timeBreaks: timeBreaks,
          timeLabel: opts.time_label || "Time",
          colorMode: colorMode
        });

        function updateTS() {
          // In scatter brush or tree mode, wait for PCA brush before showing
          if ((colorMode === "scatter brush" || colorMode === "tree") && !pcaBrushed) {
            tsChart.clear();
            tsStatus.innerHTML = selectedNodeName
              ? "Selected node: <strong>" + selectedNodeName +
                "</strong> &middot; Brush the PCA to select subjects"
              : "Selected node: <em>(none)</em>";
            return;
          }
          tsChart.update(selectedNodeValues, selectedNodeName, selectedSubjects, subjectColorMap);
          tsStatus.innerHTML = selectedNodeName
            ? "Selected node: <strong>" + selectedNodeName +
              "</strong> &middot; " + selectedSubjects.length + " subjects"
            : "Selected node: <em>(none)</em>";
        }

        function updateTSMulti(lockedNodes) {
          // In tree mode, wait for PCA brush before showing
          if (!pcaBrushed) {
            tsChart.clear();
            if (lockedNodes.length > 0) {
              var names = lockedNodes.map(function(n) { return n.name; });
              tsStatus.innerHTML = "Selected nodes: <strong>" + names.join(", ") +
                "</strong> &middot; Brush the PCA to select subjects";
            } else {
              tsStatus.innerHTML = "Selected node: <em>(none)</em>";
            }
            return;
          }
          tsChart.update_multi(lockedNodes, selectedSubjects);
          if (lockedNodes.length > 0) {
            var names = lockedNodes.map(function(n) { return n.name; });
            tsStatus.innerHTML = "Selected nodes: <strong>" + names.join(", ") +
              "</strong> &middot; " + selectedSubjects.length + " subjects";
          } else {
            tsStatus.innerHTML = "Selected node: <em>(none)</em>";
          }
        }

        // ─── Tree ───
        var treeCtrl;
        if (isTreeMode) {
          treeCtrl = phylotime.init_tree_multicolor(phylobarDiv, treeData, {
            width: opts.tree_width || 500,
            height: opts.tree_height || 300,
            tx: 10, ty: 30,
            palette: palette,
            onHover: function(value, name) {
              hoverLabel.textContent = name || "\u00A0";
            },
            onLockedChange: function(lockedNodes) {
              updateTSMulti(lockedNodes);
            }
          });
        } else {
          treeCtrl = phylotime.init_tree(phylobarDiv, treeData, {
            width: opts.tree_width || 500,
            height: opts.tree_height || 300,
            tx: 10, ty: 30,
            palette: palette,
            onHover: function(value, name) {
              hoveredValue = value;
              hoveredName = name;
              hoverLabel.textContent = name || "\u00A0";
            },
            onLockToggle: function() {
              if (!locked && hoveredName) {
                locked = true;
                treeCtrl.set_locked(true);
                hoverLabel.textContent = "\uD83D\uDD12 " + hoveredName;
                selectedNodeValues = hoveredValue;
                selectedNodeName = hoveredName;
                updateTS();
              } else if (locked) {
                locked = false;
                treeCtrl.set_locked(false);
                if (hoveredName) hoverLabel.textContent = hoveredName;
              }
            }
          });
        }

        // ─── PCA ───
        // htmlwidgets serializes data.frames column-wise; init_pca expects
        // an array of row objects, so convert if needed.
        if (pcaData.points && !Array.isArray(pcaData.points)) {
          var keys = Object.keys(pcaData.points);
          var n = pcaData.points[keys[0]].length;
          var rows = [];
          for (var i = 0; i < n; i++) {
            var row = {};
            keys.forEach(function(k) { row[k] = pcaData.points[k][i]; });
            rows.push(row);
          }
          pcaData.points = rows;
        }

        var pcaTitle = groupNames.length > 1
          ? "PCA (" + groupNames.join(" + ") + ")"
          : "PCA";

        phylotime.init_pca(pcaContainer, pcaData, {
          allSubjects: allSubjects,
          title: pcaTitle,
          timeLabel: opts.time_label || "Time",
          groupLabel: opts.group_label || "Group",
          timeRange: timeRange,
          timeBreaks: timeBreaks,
          colorMode: colorMode,
          outputEl: pcaSelected,
          clearButton: pcaClearBtn,
          onSubjectsChange: function(subjects, colorMap) {
            // An empty selection (brushes cleared or deleted) means no filter:
            // show every subject again, or in scatter brush / tree mode go
            // back to waiting for a brush.
            var empty = subjects.length === 0;
            selectedSubjects = empty ? allSubjects.slice() : subjects;
            subjectColorMap = empty ? null : (colorMap || null);
            pcaBrushed = !empty;
            if (isTreeMode) {
              var lockedNodes = treeCtrl.get_locked_nodes ? treeCtrl.get_locked_nodes() : [];
              updateTSMulti(lockedNodes);
            } else {
              updateTS();
            }
          }
        });

        // ─── Layout ───
        // Let the widget grow to fit its panels; the fixed height from R is
        // only an estimate and the PCA info box grows as samples are brushed.
        el.style.height = "auto";

        // Stack the panels in one column when the widget is too narrow for
        // the timesearcher to sit beside the tree and PCA.
        applyLayout = function() {
          grid.classList.remove("phylotime-stacked");
          var leftW = Math.max(treeCell.scrollWidth, pcaCell.scrollWidth);
          // Timesearcher SVG is 750px wide (+ border) but is only drawn once
          // a node is selected, so it can't be measured here.
          var tsW = 752;
          var gap = 16;
          grid.classList.toggle("phylotime-stacked",
                                el.clientWidth < leftW + gap + tsW);
        };
        applyLayout();
      },

      resize: function(width, height) {
        applyLayout();
      }
    };
  }
});
