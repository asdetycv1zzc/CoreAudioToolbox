#ifndef CATB_AAC_RECOVERED_BACKEND_ZERO_RUNTIME_H
#define CATB_AAC_RECOVERED_BACKEND_ZERO_RUNTIME_H

#include "analysis_initialization.h"
#include "analysis_primitives.h"
#include "analysis_transform.h"
#include "transform_plan.h"

namespace catb::aac::recovered {

// Concrete callbacks for a kind-5 backend-zero plan with exponent 6..10,
// scaleEnabled==0 and workspaceBytes==0, as created by the owned midsize plan
// factory. Other plan domains need their corresponding callbacks.
const BackendVariantZeroBindings& UnscaledMidsizeBackendZeroBindings() noexcept;

// Independently allocated holder and owned backend-zero plan. Reached callbacks
// perform no runtime DLL/file access. Workspace allocation is unnecessary for
// these plans; only holders created with the same binding set may be destroyed
// through it. The captured default normalization numerator is 1.0f.
const AnalysisInitializationBindings&
UnscaledMidsizeAnalysisInitializationBindings() noexcept;

// Generic auxiliary kernels with the backend-zero forward executor.
const AnalysisNumericalBindings&
UnscaledMidsizeAnalysisNumericalBindings() noexcept;

// Binds the caller's raw-home-slot-derived 7F8940 selector to the original
// positive 469750/46A460/46A180/46AD30 auxiliary paths. auxiliarySelector must
// outlive calls using the returned bindings; its complex FFT backend remains
// independent.
AnalysisNumericalBindings MakeUnscaledMidsizeAnalysisNumericalBindings(
    const std::int32_t* auxiliarySelector) noexcept;

}  // namespace catb::aac::recovered

#endif
