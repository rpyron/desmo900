library(ape)

# Report the smallest unrooted split that includes this tip and a reference.
# Look at either side of each edge, retaining sides with at most half the tips.
smallest_split <- function(tip, tips, subjects, sets, support, cutoff) {
    sides <- lapply(sets, function(s) if (tip %in% s) s else setdiff(tips, s))
    has_reference <- vapply(sides, function(s) any(!s %in% subjects), logical(1))
    choices <- which(!is.na(support) & support >= cutoff &
                     lengths(sides) <= length(tips) / 2 & has_reference)
    if (!length(choices)) return(list(size = NA, support = NA, members = "."))
    k <- choices[order(lengths(sides)[choices], -support[choices])[1]]
    list(size = length(sides[[k]]), support = support[k],
         members = paste(sort(sides[[k]]), collapse = ","))
}

summarize_tree <- function(tree, panel, locus, treatment) {
    tips <- tree$tip.label
    stopifnot(setequal(tips, panel$tip))
    n <- length(tips)
    subjects <- panel$tip[panel$role == "focal"]
    references <- setdiff(tips, subjects)
    distance <- cophenetic(tree)
    descendants <- function(node) {
        if (node <= n) return(tips[node])
        children <- tree$edge[tree$edge[, 1] == node, 2]
        unlist(lapply(children, descendants), use.names = FALSE)
    }
    nodes <- tree$edge[tree$edge[, 2] > n, 2]
    sets <- lapply(nodes, descendants)
    support <- as.numeric(tree$node.label[nodes - n])
    do.call(rbind, lapply(subjects, function(tip) {
        local <- smallest_split(tip, tips, subjects, sets, support, 0)
        supported <- smallest_split(tip, tips, subjects, sets, support, 80)
        distances <- sort(distance[tip, references])
        nearest <- names(distances)[abs(distances - distances[1]) < 1e-9]
        groups <- unique(panel$published_group[match(nearest, panel$tip)])
        edge <- match(match(tip, tips), tree$edge[, 2])
        data.frame(locus = locus, treatment = treatment, tip = tip,
                   terminal_length = tree$edge.length[edge],
                   nearest_reference = paste(nearest, collapse = ","),
                   nearest_group = paste(groups, collapse = ","),
                   nearest_distance = unname(distances[1]),
                   local_split_size = local$size, local_support = local$support,
                   local_members = local$members, supported_split_size = supported$size,
                   supported_support = supported$support, supported_members = supported$members)
    }))
}

args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2)
results <- list()
for (locus in c("L85", "L220")) {
    base <- file.path(args[1], locus)
    panel <- read.delim(file.path(base, "panel.tsv"))
    for (treatment in c("original", "masked", "repaired")) {
        tree <- read.tree(file.path(base, paste0(treatment, ".treefile")))
        results[[length(results) + 1]] <- summarize_tree(tree, panel, locus, treatment)
    }
}
write.table(do.call(rbind, results), file = args[2], sep = "\t",
            quote = FALSE, row.names = FALSE, na = ".")
