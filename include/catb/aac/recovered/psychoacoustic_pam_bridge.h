#ifndef CATB_AAC_RECOVERED_PSYCHOACOUSTIC_PAM_BRIDGE_H
#define CATB_AAC_RECOVERED_PSYCHOACOUSTIC_PAM_BRIDGE_H

#include <cstddef>
#include <cstdint>

namespace catb::aac::recovered {

inline constexpr std::size_t kPamSidePayloadCapacity = 120;
inline constexpr std::size_t kPamSidePayloadRows = 8;
inline constexpr std::size_t kPamSidePayloadRowCapacity = 15;

// Layout allocated by 0x1803FACE0 and written by 0x1803FA9F0.
struct PamSidePayloadRecord {
    const void* configurationView;
    float segmentSquares[kPamSidePayloadCapacity];
    float denominatorValues[kPamSidePayloadCapacity];
};

static_assert(sizeof(PamSidePayloadRecord) == 0x3c8);
static_assert(offsetof(PamSidePayloadRecord, segmentSquares) == 0x08);
static_assert(offsetof(PamSidePayloadRecord, denominatorValues) == 0x1e8);

// 0x1803FA9F0 selects 0x1803FA4D0 when the resolved DAT_1807F8940 value is
// below 1 and 0x1803FA700 otherwise; a value of -1 is resolved by 0x1803E26D0.
// The caller binds that observed branch explicitly.
enum class PamSegmentSumKernel : std::uint8_t {
    scalar,
    fourLane,
};

struct PamSidePayloadScales {
    float blockScale;  // DAT_1806372A8
    float gate;        // DAT_180635B7C
};

// Reproduces the side-payload stores from 0x1803FA9F0 using selector-zero
// multiply/scale/gate primitives. workSamples is the native *work pointer;
// blockValues is core+0x90[i]+0x7EC; elementConfiguration is
// core+8+0x10+i*0x30. The function mutates the selected workSamples window,
// then fills the side record's segmentSquares and denominatorValues planes.
// block types 0/1/3 use the plan at elementConfiguration+0x20; type 2 uses
// +0x28 and writes eight 15-float rows. Unsupported block types are no-ops.
// All native pointers, descriptor lengths, and the resulting storage ranges
// must be valid; as in the original, no capacity checks or tail clearing are
// added. Selector-zero operations are explicit and do not read native globals.
void PreparePamSidePayloadSelectorZero(
    float* workSamples,
    float* blockValues,
    PamSidePayloadRecord* sideRecord,
    const void* elementConfiguration,
    std::int32_t blockType,
    std::uint8_t applyInputWindow,
    PamSegmentSumKernel segmentKernel,
    const PamSidePayloadScales& scales) noexcept;

}  // namespace catb::aac::recovered

#endif
