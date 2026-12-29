# CPU and number of cores of the run, saved together with the runtimes of the tests:
# each simulation script is a separate job, so runtimes of different scripts are only
# comparable if the jobs ran on the same type of CPU. Needs setCores.R (ncores).
# The name of the computer is not saved (on the HPC it is in hpc/logs).
cpuModel <- function() {
  if (file.exists("/proc/cpuinfo")) {          # Linux
    cpu <- grep("^model name", readLines("/proc/cpuinfo"), value = TRUE)[1]
    return(sub("^model name\\s*:\\s*", "", cpu))
  }
  if (Sys.info()[["sysname"]] == "Darwin")     # Mac
    return(system("sysctl -n machdep.cpu.brand_string", intern = TRUE))
  NA_character_
}
run.info <- c(cpu = cpuModel(), cores = ncores)
