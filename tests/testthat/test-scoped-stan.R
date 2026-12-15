skip_if_no_cmdstan()

scoped_fns <- function() {
  data <- as_epidist_tree_model(
    toy_linelist(), toy_structure()$delays,
    max_delay = 6L, obs_date = as.Date("2025-01-10"), primary = "uniform"
  )
  return(compile_edt_functions(data))
}

test_that("epidisttree_node_kernel() matches the R kernel", {
  fns <- scoped_fns()
  D <- 7L
  nodes <- ref_nodes(3L)
  cases <- list(
    list("lognormal", list(0.3, 0.5), c(0.3, 0.5)),
    list("gamma", list(2, 1.5), c(1.5, 0.75))
  )
  for (cs in cases) {
    id <- primarycensored::pcd_stan_dist_id(cs[[1]])
    for (parent in c(FALSE, TRUE)) {
      for (child in c(FALSE, TRUE)) {
        if (!parent && !child) next
        want <- ref_qkernel(cs[[1]], cs[[2]], D, nodes, parent, child)
        for (i in seq_len(if (parent) 3L else 1L)) {
          got <- fns$epidisttree_node_kernel(
            D, id, cs[[3]], 1L, numeric(0), if (parent) nodes$u[i] else -1,
            nodes$u, nodes$glw, as.integer(child)
          )
          expect_equal(
            unname(got), matrix(want[1, , i, ], nrow = D),
            tolerance = 1e-6, label = paste(cs[[1]], parent, child, i)
          )
        }
      }
    }
  }
})
