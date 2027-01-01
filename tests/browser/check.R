# Browser check for unaligned time data. Run from the package root:
#   CHROMOTE_CHROME=/path/to/chrome-headless-shell Rscript tests/browser/check.R
# Screenshots are written to PHYLOTIME_SHOTS (default: a temporary directory).

stopifnot(requireNamespace("chromote"), requireNamespace("phylobar"))
lib <- tempfile("lib")
dir.create(lib)
install.packages(".", lib = lib, repos = NULL, type = "source", quiet = TRUE)
library(phylotime, lib.loc = lib)

shots <- Sys.getenv("PHYLOTIME_SHOTS", tempfile("shots"))
dir.create(shots, showWarnings = FALSE, recursive = TRUE)
site <- tempfile("site")
dir.create(site)

# Six subjects with their own visit times; S6 is seen once.
set.seed(1)
visits <- list(S1 = c(0, 3, 9, 20), S2 = c(1, 8, 15), S3 = c(0, 6, 12, 18, 24),
               S4 = c(2, 21), S5 = c(5, 10, 11, 23), S6 = 14)
subject_id <- rep(names(visits), lengths(visits))
timepoint <- unlist(visits, use.names = FALSE)
n <- length(timepoint)
otus <- paste0("OTU", 1:12)
x <- matrix(rpois(n * 12, 20), n, 12, dimnames = list(NULL, otus))
x[, 1:4] <- x[, 1:4] + outer(timepoint, c(3, 2, 1, 1))
x <- x / rowSums(x)
taxonomy <- cbind(Kingdom = "Bacteria",
                  Phylum = rep(c("Firmicutes", "Bacteroidetes", "Proteobacteria"), each = 4),
                  Class = paste0("Class", rep(1:6, each = 2)))
rownames(taxonomy) <- otus
group <- ifelse(subject_id %in% c("S1", "S2", "S3"), "A", "B")

widget <- function(color = NULL, ...) {
    phylotime(x, taxonomy, subject_id, timepoint, group = group,
              color = color, time_label = "Day", ...)
}
save_page <- function(w, name) {
    path <- file.path(site, paste0(name, ".html"))
    htmlwidgets::saveWidget(w, path, selfcontained = FALSE,
                            libdir = paste0(name, "_files"))
    path
}

session <- chromote::ChromoteSession$new(width = 1300, height = 1900)
errors <- character(0)
session$Runtime$enable()
session$Runtime$exceptionThrown(callback_ = function(m) {
    errors <<- c(errors, m$exceptionDetails$exception$description)
})
session$Runtime$consoleAPICalled(callback_ = function(m) {
    if (m$type == "error") {
        errors <<- c(errors, paste(vapply(m$args, function(a) {
            format(a$value %||% a$description)
        }, ""), collapse = " "))
    }
})
`%||%` <- function(a, b) if (is.null(a)) b else a

js <- function(code) {
    session$Runtime$evaluate(code, returnByValue = TRUE)$result$value
}
open_page <- function(path) {
    session$go_to(paste0("file://", path), delay = 1.5)
}
mouse <- function(type, x, y, ...) {
    session$Input$dispatchMouseEvent(type = type, x = x, y = y, ...)
}
hover <- function(x, y) {
    mouse("mouseMoved", x, y)
    Sys.sleep(0.3)
}
drag <- function(x0, y0, x1, y1) {
    mouse("mouseMoved", x0, y0)
    mouse("mousePressed", x0, y0, button = "left", buttons = 1, clickCount = 1)
    for (f in c(0.25, 0.5, 0.75, 1)) {
        mouse("mouseMoved", x0 + f * (x1 - x0), y0 + f * (y1 - y0),
              button = "left", buttons = 1)
    }
    mouse("mouseReleased", x1, y1, button = "left", clickCount = 1)
    Sys.sleep(0.4)
}
space <- function() {
    for (type in c("keyDown", "keyUp")) {
        session$Input$dispatchKeyEvent(type = type, key = " ", code = "Space")
    }
    Sys.sleep(0.4)
}
# Center of the i-th element matching a selector, in viewport pixels.
center <- function(selector, i = 0) {
    r <- js(sprintf(
        "(() => { const r = document.querySelectorAll('%s')[%d].getBoundingClientRect();
          return [r.x + r.width / 2, r.y + r.height / 2]; })()", selector, i))
    unlist(r)
}
count <- function(selector) {
    js(sprintf("document.querySelectorAll('%s').length", selector))
}
lock_node <- function(i) {
    p <- center(".phylotime-tree #tree circle", i)
    hover(p[1] + 1, p[2])
    hover(p[1], p[2])
    space()
}
brush_all <- function() {
    r <- unlist(js(
        "(() => { const r = document.querySelector('.brush:last-of-type .overlay, .brush .overlay').getBoundingClientRect();
          return [r.x, r.y, r.width, r.height]; })()"))
    drag(r[1] + 1, r[2] + 1, r[1] + r[3] - 1, r[2] + r[4] - 1)
}
shot <- function(name) {
    session$screenshot(file.path(shots, paste0(name, ".png")), selector = ".phylotime")
}

failures <- character(0)
check <- function(label, ok) {
    cat(if (isTRUE(ok)) "ok   " else "FAIL ", label, "\n", sep = "")
    if (!isTRUE(ok)) failures <<- c(failures, label)
}

modes <- list(default = NULL, timepoint = "timepoint",
              brush = "scatter brush", tree = "tree")
for (name in names(modes)) {
    breaks <- if (name == "timepoint") c(Start = 0, Mid = 12, End = 24)
    open_page(save_page(widget(modes[[name]], time_breaks = breaks), name))
    check(paste(name, "PCA has one point per record"), count(".point") == n)
    lock_node(1)
    if (name == "tree") lock_node(2)
    if (name %in% c("brush", "tree")) brush_all()
    n_lines <- if (name == "tree") 2 else 1
    check(paste(name, "one dot per measured record"), count(".ts-dot") == n * n_lines)
    check(paste(name, "one line per subject"), count(".ts-line") == 6 * n_lines)
    check(paste(name, "color bars"),
          count(".phylotime-colorbar") == if (name %in% c("brush", "tree")) 0 else 2)
    shot(name)
}

# Hovering the tree previews a node for all subjects, before Space or a brush.
hover_node <- function(i) {
    p <- center(".phylotime-tree #tree circle", i)
    hover(p[1], p[2])
}
status <- function() js("document.querySelector('.phylotime-ts-status').textContent")
for (name in names(modes)) {
    open_page(save_page(widget(modes[[name]]), paste0("preview_", name)))
    hover_node(1)
    first <- status()
    check(paste(name, "hover shows every subject"),
          count(".ts-line") == 6 && count(".ts-dot") == n)
    hover_node(2)
    check(paste(name, "series follow the pointer"), status() != first)
    hover(1, 1)
    check(paste(name, "the last preview stays"), count(".ts-line") == 6)
    shot(paste0("preview_", name))

    # A locked node survives crossing other nodes on the way to the chart.
    lock_node(1)
    locked <- status()
    hover_node(2)
    check(paste(name, "lines while previewing beside a locked node"),
          count(".ts-line") == if (name == "tree") 12 else 6)
    shot(paste0("locked_", name))
    hover(1, 1)
    check(paste(name, "only the locked node stays"),
          status() == locked && count(".ts-line") == 6)
}

# Groups that change over time: one shape per group, and no cohort title
phase <- ifelse(timepoint < 5, "early", ifelse(timepoint < 15, "middle", "late"))
open_page(save_page(phylotime(x, taxonomy, subject_id, timepoint, group = phase,
                              group_label = "Phase"), "phase"))
texts <- unlist(js("Array.from(document.querySelectorAll('.phylotime-grid-pca text')).map(t => t.textContent)"))
check("group legend uses group_label", all(c("Phase", "early", "middle", "late") %in% texts))
check("points have one shape per group",
      js("new Set(Array.from(document.querySelectorAll('.point')).map(p => p.getAttribute('d'))).size") == 3)

# The time series uses the same shapes, also after hovering and brushing.
# A path's letters identify its symbol whatever its size.
shape_of <- function(selector) {
    unlist(js(sprintf("Array.from(document.querySelectorAll('%s')).map(e =>
        e.__data__.subject + ' ' + e.__data__.timepoint + ' ' +
        e.getAttribute('d').replace(/[^A-Za-z]/g, ''))", selector)))
}
same_shapes <- function(label) {
    check(label, setequal(shape_of(".ts-dot"), shape_of(".point")))
}
for (mode in list(NULL, "scatter brush", "tree")) {
    name <- if (is.null(mode)) "default" else mode
    open_page(save_page(phylotime(x, taxonomy, subject_id, timepoint, group = phase,
                                  color = mode), paste0("shapes_", sub(" ", "_", name))))
    lock_node(1)
    if (!is.null(mode)) brush_all()
    same_shapes(paste(name, "time-series shapes match the PCA"))
    p <- center(".ts-dot", 3)
    hover(p[1], p[2])
    same_shapes(paste(name, "shapes are kept while hovering"))
    hover(1, 1)
    same_shapes(paste(name, "shapes are kept after hovering"))
}
shot("shapes")

# Hover behavior, default mode
open_page(save_page(widget(), "hover"))
lock_node(1)
tooltip <- function() {
    js("(() => { const t = document.querySelector('.ts-tooltip');
        return t.style.display === 'none' ? '' : t.textContent; })()")
}
dots <- js("Array.from(document.querySelectorAll('.ts-dot')).map(d => {
    const r = d.getBoundingClientRect();
    return [d.__data__.subject, r.x + r.width / 2, r.y + r.height / 2]; })")
dots <- data.frame(subject = vapply(dots, `[[`, "", 1),
                   x = vapply(dots, function(d) as.numeric(d[[2]]), 0),
                   y = vapply(dots, function(d) as.numeric(d[[3]]), 0))
single <- dots[dots$subject == "S6", ]
hover(single$x, single$y)
got <- tooltip()
check(sprintf("hovering a single-visit subject names it (got '%s' at %.0f, %.0f)",
              got, single$x, single$y), got == "S6")
shot("hover_single")

# Two visits far apart: the middle of the line selects nothing.
open_page(save_page(phylotime(x[1:4, ], taxonomy, c("P", "P", "Q", "Q"),
                              c(0, 100, 0, 100)), "gap"))
lock_node(1)
ends <- js("Array.from(document.querySelectorAll('.ts-dot')).map(d => {
    const r = d.getBoundingClientRect();
    return [r.x + r.width / 2, r.y + r.height / 2]; })")
ends <- matrix(unlist(ends), ncol = 2, byrow = TRUE)
middle <- (ends[1, ] + ends[2, ]) / 2
hover(middle[1], middle[2])
check("hovering a line between visits selects nothing", tooltip() == "")
hover(ends[2, 1], ends[2, 2])
check("hovering a visit selects its subject", tooltip() == "P")

# A phylotime and a phylobar widget on the same page
set.seed(2)
bar_x <- matrix(rpois(60, 10), 5, 12, dimnames = list(paste0("sample", 1:5), otus))
bar_tree <- ape::as.phylo(hclust(dist(t(bar_x))))
page <- file.path(site, "both.html")
old <- setwd(site)
htmltools::save_html(htmltools::tagList(
    widget(), phylobar::phylobar(bar_x, bar_tree, width = 700, height = 400)
), page, libdir = "both_files")
setwd(old)
open_page(page)
check("both widgets draw their trees",
      js("document.querySelectorAll('.phylotime #tree circle').length > 0 &&
          document.querySelectorAll('.phylobar #tree circle').length > 0"))
check("phylobar draws its bars", count(".phylobar #bars rect") > 0)
check("phylotime draws its PCA", count(".point") == n)
p <- center(".phylobar #tree circle", 1)
hover(p[1], p[2])
lock_node(1)
check("phylotime still locks beside phylobar", count(".ts-dot") == n)
session$screenshot(file.path(shots, "both.png"), selector = "body")

session$close()
check(paste(c("no console errors", errors), collapse = "\n     "), length(errors) == 0)
cat("Screenshots:", shots, "\n")
if (length(failures)) stop(length(failures), " browser check(s) failed")
