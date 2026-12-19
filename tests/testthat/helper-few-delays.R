# Toy line lists have few delays, so the default maximum delay warns that it
# comes from fewer than 20. The tests call this version, which leaves that
# warning out. The tests of the warning call the package's own function.
as_epidist_tree_model <- function(...) {
  return(withCallingHandlers(
    epidisttree::as_epidist_tree_model(...),
    epidisttree_few_delays = function(cnd) rlang::cnd_muffle(cnd)
  ))
}
