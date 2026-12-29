# Checks the installed DHARMa before running the simulations (needs library(DHARMa)).
# The version number alone is not enough: 0.6.0 without reproducible parallel runs
# in runBenchmarks() (florianhartig/DHARMa#705) would ignore set.seed() on the workers.
if (packageVersion("DHARMa") < "0.6.0" ||
    !"seed" %in% names(formals(DHARMa::runBenchmarks)))
  stop("These simulations need DHARMa >= 0.6.0 with reproducible parallel runs in ",
       "runBenchmarks(). See README.md for the installation.")

# saved together with the simulation results (commit only if installed from GitHub)
dharma.version <- c(version = as.character(packageVersion("DHARMa")),
                    commit = packageDescription("DHARMa")$RemoteSha)
