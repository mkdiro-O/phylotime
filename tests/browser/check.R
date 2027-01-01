# Browser checks for unaligned time data. Run from the package root:
#   CHROMOTE_CHROME=/path/to/chrome-headless-shell Rscript tests/browser/check.R
# Screenshots are written to PHYLOTIME_SHOTS (default: a temporary directory).

lib <- tempfile("lib")
shots <- Sys.getenv("PHYLOTIME_SHOTS", tempfile("shots"))
site <- tempfile("site")
for (dir in c(lib, shots, site)) dir.create(dir, showWarnings = FALSE, recursive = TRUE)
install.packages(".", lib = lib, repos = NULL, type = "source", quiet = TRUE)
library(phylotime, lib.loc = lib)

# Data: six subjects with their own visit times (S6 is seen once) ---------------

set.seed(1)
visits <- list(S1 = c(0, 3, 9, 20), S2 = c(1, 8, 15), S3 = c(0, 6, 12, 18, 24),
               S4 = c(2, 21), S5 = c(5, 10, 11, 23), S6 = 14)
subject <- rep(names(visits), lengths(visits))
time <- unlist(visits, use.names = FALSE)
n <- length(time)
otus <- paste0("OTU", 1:12)
x <- matrix(rpois(n * 12, 20), n, 12, dimnames = list(NULL, otus))
x[, 1:4] <- x[, 1:4] + outer(time, c(3, 2, 1, 1))
x <- x / rowSums(x)
taxonomy <- cbind(Kingdom = "Bacteria",
                  Phylum = rep(c("Firmicutes", "Bacteroidetes", "Proteobacteria"), each = 4),
                  Class = paste0("Class", rep(1:6, each = 2)))
rownames(taxonomy) <- otus
# The group changes over time, so one subject has several shapes.
phase <- as.character(cut(time, c(-Inf, 4, 14, Inf), c("early", "middle", "late")))

widget <- function(...) {
    phylotime(x, taxonomy, subject, time, group = phase, group_label = "Phase", ...)
}

# Browser helpers --------------------------------------------------------------

session <- chromote::ChromoteSession$new(width = 1300, height = 1900)
errors <- character(0)
invisible(session$Runtime$enable())
invisible(session$Runtime$exceptionThrown(callback_ = function(m) {
    errors <<- c(errors, m$exceptionDetails$exception$description)
}))
invisible(session$Runtime$consoleAPICalled(callback_ = function(m) {
    if (m$type == "error") errors <<- c(errors, jsonlite::toJSON(m$args, auto_unbox = TRUE))
}))

js <- function(code) session$Runtime$evaluate(code, returnByValue = TRUE)$result$value
count <- function(selector) js(sprintf("document.querySelectorAll('%s').length", selector))

# One row per matching element: center, size, and (for data marks) the subject
# and symbol. A path's letters identify its symbol whatever its size.
marks <- function(selector) {
    rows <- js(sprintf("Array.from(document.querySelectorAll('%s'), e => {
        const r = e.getBoundingClientRect(), d = e.__data__ || {};
        return {x: r.x + r.width / 2, y: r.y + r.height / 2, w: r.width, h: r.height,
                subject: String(d.subject), time: String(d.timepoint),
                shape: (e.getAttribute('d') || '').replace(/[^A-Za-z]/g, '')};
    })", selector))
    do.call(rbind, lapply(rows, as.data.frame))
}

# Render htmlwidget(s) to a page and load it.
open_page <- function(name, ...) {
    old <- setwd(site)
    on.exit(setwd(old))
    htmltools::save_html(htmltools::tagList(...), paste0(name, ".html"),
                         libdir = paste0(name, "_files"))
    session$go_to(paste0("file://", normalizePath(paste0(name, ".html"))), delay = 1.5)
}

mouse <- function(type, x, y, ...) {
    session$Input$dispatchMouseEvent(type = type, x = x, y = y, ...)
}
hover <- function(x, y) {
    mouse("mouseMoved", x, y)
    Sys.sleep(0.3)
}
# Hover the i-th node of a tree and press Space to lock it.
lock_node <- function(i = 1, tree = ".phylotime-tree") {
    p <- marks(paste(tree, "#tree circle"))[i, ]
    hover(p$x + 1, p$y)
    hover(p$x, p$y)
    for (type in c("keyDown", "keyUp")) {
        session$Input$dispatchKeyEvent(type = type, key = " ", code = "Space")
    }
    Sys.sleep(0.4)
}
# Drag a brush from corner to corner of the first brushable area.
brush_all <- function() {
    r <- marks(".brush .overlay")[1, ]
    from <- c(r$x - r$w / 2 + 1, r$y - r$h / 2 + 1)
    to <- c(r$x + r$w / 2 - 1, r$y + r$h / 2 - 1)
    hover(from[1], from[2])
    mouse("mousePressed", from[1], from[2], button = "left", buttons = 1, clickCount = 1)
    for (f in c(0.25, 0.5, 0.75, 1)) {
        p <- from + f * (to - from)
        mouse("mouseMoved", p[1], p[2], button = "left", buttons = 1)
    }
    mouse("mouseReleased", to[1], to[2], button = "left", clickCount = 1)
    Sys.sleep(0.4)
}
tooltip <- function() {
    js("(() => { const t = document.querySelector('.ts-tooltip');
        return t.style.display === 'none' ? '' : t.textContent; })()")
}
shot <- function(name, selector = ".phylotime") {
    invisible(session$screenshot(file.path(shots, paste0(name, ".png")), selector = selector))
}

failures <- character(0)
check <- function(label, ok) {
    cat(if (isTRUE(ok)) "ok   " else "FAIL ", label, "\n", sep = "")
    if (!isTRUE(ok)) failures <<- c(failures, label)
}
same_shapes <- function(label) {
    key <- function(m) paste(m$subject, m$time, m$shape)
    check(label, setequal(key(marks(".ts-dot")), key(marks(".point"))))
}

# Every color mode: counts, color bars, and shapes -----------------------------

modes <- list(default = NULL, timepoint = "timepoint",
              brush = "scatter brush", tree = "tree")
for (name in names(modes)) {
    brushing <- name %in% c("brush", "tree")
    breaks <- if (name == "timepoint") c(Start = 0, Mid = 12, End = 24)
    open_page(name, widget(color = modes[[name]], time_breaks = breaks))
    check(paste(name, "PCA has one point per record"), count(".point") == n)

    lock_node(1)
    if (name == "tree") lock_node(2)
    if (brushing) brush_all()
    lines <- if (name == "tree") 2 else 1
    check(paste(name, "one dot per measured record"), count(".ts-dot") == n * lines)
    check(paste(name, "one line per subject"), count(".ts-line") == 6 * lines)
    check(paste(name, "color bars"),
          count(".phylotime-colorbar") == if (brushing) 0 else 2)
    shot(name)

    same_shapes(paste(name, "time-series shapes match the PCA"))
    p <- marks(".ts-dot")[4, ]
    hover(p$x, p$y)
    same_shapes(paste(name, "shapes are kept while hovering"))
    hover(1, 1)
    same_shapes(paste(name, "shapes are kept after hovering"))
}

legend <- unlist(js("Array.from(document.querySelectorAll('.phylotime-grid-pca text'),
                                t => t.textContent)"))
check("group legend uses group_label", all(c("Phase", "early", "middle", "late") %in% legend))
check("points have one shape per group", length(unique(marks(".point")$shape)) == 3)

# Hovering ---------------------------------------------------------------------

open_page("hover", widget())
lock_node()
dots <- marks(".ts-dot")
single <- dots[dots$subject == "S6", ]
hover(single$x, single$y)
check("hovering a single-visit subject names it", tooltip() == "S6")
shot("hover_single")

# Two visits far apart: the middle of the line selects nothing.
open_page("gap", phylotime(x[1:4, ], taxonomy, c("P", "P", "Q", "Q"), c(0, 100, 0, 100)))
lock_node()
ends <- marks(".ts-dot")[1:2, ]
hover(mean(ends$x), mean(ends$y))
check("hovering a line between visits selects nothing", tooltip() == "")
hover(ends$x[2], ends$y[2])
check("hovering a visit selects its subject", tooltip() == "P")

# A phylotime and a phylobar widget on the same page ---------------------------

set.seed(2)
bar_x <- matrix(rpois(60, 10), 5, 12, dimnames = list(paste0("sample", 1:5), otus))
bar_tree <- ape::as.phylo(hclust(dist(t(bar_x))))
open_page("both", widget(), phylobar::phylobar(bar_x, bar_tree, width = 700, height = 400))
check("both widgets draw their trees",
      count(".phylotime #tree circle") > 0 && count(".phylobar #tree circle") > 0)
check("phylobar draws its bars", count(".phylobar #bars rect") > 0)
check("phylotime draws its PCA", count(".point") == n)
p <- marks(".phylobar #tree circle")[2, ]
hover(p$x, p$y)
lock_node()
check("phylotime still locks beside phylobar", count(".ts-dot") == n)
shot("both", "body")

invisible(session$close())
check(paste(c("no console errors", errors), collapse = "\n     "), length(errors) == 0)
cat("Screenshots:", shots, "\n")
if (length(failures)) stop(length(failures), " browser check(s) failed")
