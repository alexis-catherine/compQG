## How this skeleton maps onto the usual usethis workflow.
## You do NOT need to run these again; they are here so you can see which
## command produces which file, and reuse them for your next package.
## (The dev/ folder is listed in .Rbuildignore, so it is not shipped.)

# usethis::create_package("~/compQG")      # DESCRIPTION, NAMESPACE, R/, .Rbuildignore
# usethis::use_gpl3_license()              # License: GPL (>= 3), same family as MCMCglmm
# usethis::use_package("MCMCglmm")         # adds to Imports in DESCRIPTION
# usethis::use_package("coda")
# usethis::use_package("MASS")
# usethis::use_testthat(3)                 # tests/testthat.R + Suggests: testthat
# usethis::use_test("transform")           # tests/testthat/test-transform.R
# usethis::use_package_doc()               # R/compQG-package.R
# usethis::use_git()

## The everyday loop while developing:
# devtools::load_all()    # Ctrl/Cmd+Shift+L: load the package as if installed
# devtools::document()    # Ctrl/Cmd+Shift+D: roxygen comments -> man/*.Rd + NAMESPACE
# devtools::test()        # Ctrl/Cmd+Shift+T: run tests/testthat
# devtools::check()       # Ctrl/Cmd+Shift+E: full R CMD check, aim for 0/0/0

## Before choosing a final name:
# available::available("compQG")
