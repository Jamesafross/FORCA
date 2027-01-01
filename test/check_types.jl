# check_types.jl
# `make types`: JET reads the package without running it, and follows the types of the
# values through every function. It finds calls that no method accepts, fields and names
# that do not exist, and variables that may not be defined yet. Fails if it finds any.
#
# Not part of `make test`: it takes about five minutes, and a version of JET belongs to a
# few versions of Julia. On GitHub it is the job `types`.

using Forca, JET

# only Forca's own code: what it calls in other packages is not ours to fix
result = report_package(Forca; target_modules=(Forca,), toplevel_logger=nothing)
show(stdout, MIME"text/plain"(), result)
println()
exit(isempty(JET.get_reports(result)) ? 0 : 1)
