#ifndef CATB_AAC_RECOVERED_PSYCHOACOUSTIC_OUTPUT_H
#define CATB_AAC_RECOVERED_PSYCHOACOUSTIC_OUTPUT_H

#include <cstdint>

namespace catb::aac::recovered {

// Original 4056E0: apply the descriptor's coefficient sequence starting at band
// descriptor+30 for the wrapped sum of +30 and +34. Coefficients start at +28.
// The original four-element order, including its second multiply's operand
// order, is retained. Reached coefficient/sample addresses must be valid.
void ApplyPsychoacousticDescriptorWeights(
    const void* descriptor, float* bandValues) noexcept;

// Original 3FFF00: optional metadata contributes row*1CC+790 coefficients only
// when metadata exists and its first byte equals 1. This applies existing
// channel-tool output; it does not construct that tool's analysis or state.
void ApplyPsychoacousticChannelWeights(
    const void* metadata, std::int32_t rowIndex, std::int32_t bandCount,
    float* bandValues) noexcept;

// Actual 3E2DC0 post-403380 output connection: publish +48/+38 to +7EC/+9CC for
// ordinary blocks, or +50/+40 to eight 15-float rows for type 2. Then apply the
// descriptor and optional channel-tool weights to the published +7EC plane.
//
// longDescriptor/shortDescriptor are the native per-channel window descriptors
// from configuration+30/+38 (plus channel*30). Their first QWORD points at the
// SFB header whose ushort+2 is the copy count. modelParameters+2C/+30 supply
// the separate channel-weight counts, as in the caller. Only the selected
// descriptor is used.
// Preconditions: block types 0..3, long counts 1..52, short counts 1..15, a
// native-compatible 0xD90 block with initialized model output and valid rows.
// The subsequent type-2 decision/grouping update remains a separate operation.
void PublishPsychoacousticModelOutputs(
    void* block, std::int32_t blockType, const void* modelParameters,
    const void* longDescriptor, const void* shortDescriptor,
    const void* optionalChannelMetadata) noexcept;

// Full post-model fragment through the original short-window grouping update.
// The selected short header provides that update's count; channel+248 must
// reference the initialized decision state when blockType==2.
void FinalizePsychoacousticChannelOutput(
    void* channel, void* block, std::int32_t blockType,
    const void* modelParameters, const void* longDescriptor,
    const void* shortDescriptor, const void* optionalChannelMetadata) noexcept;

}  // namespace catb::aac::recovered

#endif
