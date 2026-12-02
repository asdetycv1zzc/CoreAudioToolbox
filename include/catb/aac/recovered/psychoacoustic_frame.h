#ifndef CATB_AAC_RECOVERED_PSYCHOACOUSTIC_FRAME_H
#define CATB_AAC_RECOVERED_PSYCHOACOUSTIC_FRAME_H

#include <cstdint>

namespace catb::aac::recovered {

// Actual 3E2DC0 phase from model-source planes through the per-channel model,
// output publication/weighting and dynamic short grouping. Input decisions,
// window/transform and any preceding channel filtering must already be done.
// separateOutputs is the native first-channel +148/+150 relation captured
// before analysis, not a per-channel decision made inside this phase.
//
// nativeCore uses the original 0x2b8 layout: channels at +10, optional metadata
// at +50, model blocks at +90, sequences at +190 and configuration at +8.
// configuration+8 supplies the initialized numeric model/workspace; long and
// short output descriptors are configuration+30/+38, with 0x30 channel stride.
// Supports 1024/128, 1..8 channels and the component model's finite/captured
// ranges. Nested allocations must retain their component-owned lifetimes.
// Returns the model status unchanged, otherwise zero after all channels.
std::uint64_t ProcessPsychoacousticFrameSelectorZero(
    void* nativeCore, bool separateOutputs,
    std::int32_t processingMode) noexcept;

}  // namespace catb::aac::recovered

#endif
