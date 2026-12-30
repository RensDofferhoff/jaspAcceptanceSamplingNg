#' Module descriptor for `jaspAcceptanceSamplingNg` (discovered by `jaspNg`).
#' @export
MODULE <- jaspNg::jasp_module(
  name     = "jaspAcceptanceSamplingNg",
  version  = "0.1.0",
  analyses = list(
    CreateAttributePlan  = CreateAttributePlan,
    AnalyzeAttributePlan = AnalyzeAttributePlan,
    CreateVariablePlan   = CreateVariablePlan,
    AnalyzeVariablePlan  = AnalyzeVariablePlan,
    DecideVariableLots   = DecideVariableLots,
    BayesianSampling     = BayesianSampling,
    BayesianSSMforAS     = BayesianSSMforAS
  )
)

.onLoad <- function(libname, pkgname) {
  jaspNg::jasp_bind_package_metadata(asNamespace(pkgname), pkgname)
}
