#ifndef CATB_AAC_RECOVERED_PAM_WORK_STATE_H
#define CATB_AAC_RECOVERED_PAM_WORK_STATE_H

#include "analysis_input.h"
#include "psychoacoustic_pam_bridge.h"

#include <cstddef>
#include <cstdint>

namespace catb::aac::recovered {

inline constexpr std::size_t kPamWorkDescriptorBytes = 0xBD0;
struct OwnedPamWorkState;

// Owns the side/work objects created by 3FACE0 and 3FD240 and establishes the
// actual source aliases from 3D3830. nativeConfiguration is the stable native
// F9460 configuration view: side.configurationView is its +8 pointer slot,
// rather than the pointee stored in that slot. All configuration and channel
// objects remain borrowed and must outlive this owner.
//
// Supports 1..8 fully allocated native-compatible analysis channels. Work+0
// names channel.samples, +8 plane1e0, +10 segmentPlanes, +9C0 the transformed
// pointer pair at channel+148, and +9C8 the eight input pairs at channel+158.
// Remaining side/work bytes start at zero, as in the original constructors;
// per-frame side production and PreparePamWorkDescriptor must precede consumers.
//
// Returns 0 on success, -8 for null out, -6 for invalid configuration/channel
// references, and -9 for allocation failure. Only success changes *out.
std::int32_t CreateOwnedPamWorkState(
    OwnedPamWorkState** out,
    const void* nativeConfiguration,
    AnalysisInputChannel* const* channels,
    std::uint32_t channelCount) noexcept;

void* GetOwnedPamWorkDescriptor(
    OwnedPamWorkState* owner, std::uint32_t channelIndex) noexcept;
const void* GetOwnedPamWorkDescriptor(
    const OwnedPamWorkState* owner, std::uint32_t channelIndex) noexcept;
PamSidePayloadRecord* GetOwnedPamSidePayload(
    OwnedPamWorkState* owner, std::uint32_t channelIndex) noexcept;
const PamSidePayloadRecord* GetOwnedPamSidePayload(
    const OwnedPamWorkState* owner, std::uint32_t channelIndex) noexcept;

// Releases only the owned side/work storage. Null is a no-op; configuration,
// samples, power planes and all channel pointer tables remain caller-owned.
void DestroyOwnedPamWorkState(OwnedPamWorkState* owner) noexcept;

}  // namespace catb::aac::recovered

#endif
