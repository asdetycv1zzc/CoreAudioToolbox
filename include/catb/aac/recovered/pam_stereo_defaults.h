#ifndef CATB_AAC_RECOVERED_PAM_STEREO_DEFAULTS_H
#define CATB_AAC_RECOVERED_PAM_STEREO_DEFAULTS_H

#include "frame_assembly.h"
#include "pam_stereo_selection.h"

namespace catb::aac::recovered {

const PamStereoSelectionStaticData& NativePamStereoSelectionStaticData() noexcept;

// Uses the captured pair kernels and the original CPU-selected correlation
// path; error behavior uses the outer frame-assembly callbacks.
PamStereoSelectionBindings MakeNativePamStereoSelectionBindings(
    FrameAssemblyErrorFactory createError,
    FrameAssemblyErrorReporter reportError, std::int32_t cpuSelector = 0) noexcept;

}  // namespace catb::aac::recovered

#endif
