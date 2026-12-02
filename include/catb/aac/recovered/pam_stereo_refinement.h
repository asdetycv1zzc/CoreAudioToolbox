#ifndef CATB_AAC_RECOVERED_PAM_STEREO_REFINEMENT_H
#define CATB_AAC_RECOVERED_PAM_STEREO_REFINEMENT_H

#include "pam_channel_tools.h"

namespace catb::aac::recovered {

// Original 0x18040F4F0 in native argument order. Numeric work is implemented
// directly; the stereo binding retains 40C700's CPU correlation dispatch.
// Bindings also carry host error services plus the exact
// scalar 0x1806029D0 service on base [0.05, 1.05], exponent -0.4 only.
// No 0x18040F4F0, per-band or 0x18040CE00 operation callback is used.
// Returns null on success, or the host error-reporter result on native failure.
void* ProcessPamStereoRefinement(
    void* payload, void* encodingA, void* encodingB,
    void* workA, void* workB,
    const PamChannelToolBindings& bindings);

}  // namespace catb::aac::recovered

#endif
