# Stable installed-environment metadata only; no installation or model fitting.
args <- commandArgs(trailingOnly=TRUE)
if (length(args) < 1L || any(!nzchar(args))) stop("Declare method packages")
for (package in unique(c("jsonlite", args))) {
  if (!requireNamespace(package, quietly=TRUE)) stop(paste("Required R package unavailable:", package))
}
packages <- sort(unique(c(args, loadedNamespaces())))
package_info <- lapply(packages, function(package) list(
  version=as.character(utils::packageVersion(package)),
  path=normalizePath(find.package(package), mustWork=TRUE)
))
names(package_info) <- packages
runtime_candidates <- c(
  file.path(R.home(), "bin", "R"), file.path(R.home(), "bin", "exec", "R"),
  file.path(R.home(), "lib", "libR.dylib"), file.path(R.home(), "lib", "libR.so"),
  file.path(R.home(), "lib", "libRblas.dylib"), file.path(R.home(), "lib", "libRlapack.dylib"),
  file.path(R.home(), "lib", "libRblas.so"), file.path(R.home(), "lib", "libRlapack.so")
)
loaded_dlls <- unlist(lapply(getLoadedDLLs(), function(x) x[["path"]]), use.names=FALSE)
runtime_files <- sort(unique(normalizePath(c(runtime_candidates[file.exists(runtime_candidates)],
  loaded_dlls[nzchar(loaded_dlls) & file.exists(loaded_dlls)]), mustWork=TRUE)))
jsonlite::write_json(list(
  r_version=R.version.string, platform=R.version$platform,
  r_home=normalizePath(R.home(),mustWork=TRUE),
  r_library_path=normalizePath(file.path(R.home(),"lib"),mustWork=TRUE), packages=package_info,
  runtime_files=runtime_files
), stdout(), auto_unbox=TRUE, pretty=FALSE, null="null")
