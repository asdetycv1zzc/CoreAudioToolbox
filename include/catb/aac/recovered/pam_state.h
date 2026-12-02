#ifndef CATB_AAC_RECOVERED_PAM_STATE_H
#define CATB_AAC_RECOVERED_PAM_STATE_H

#include <cstddef>
#include <cstdint>

namespace catb::aac::recovered {

struct OwnedPamState;

inline constexpr std::size_t kOwnedPamOwnerAllocationBytes = 0x8348;
inline constexpr std::size_t kOwnedPamProcessingPrefixBytes = 0x344;
inline constexpr std::size_t kOwnedPamChannelBufferBytes = 0x1000;
inline constexpr std::size_t kOwnedPamChannelStateBytes = 0xC620;
inline constexpr std::int32_t kOwnedPamMaximumChannels = 8;

// Typed input for the fields actually consumed by native 3E5540. Type 1 uses
// both channels/groups, corresponding to native record +8/+C and +10/+14.
// Types 0, 2 and 3 use firstChannel/firstGroup, corresponding to +8/+C; their
// secondChannel/secondGroup fields are ignored. Native record +4 is not read.
struct PamOwnerElement {
    std::int32_t type;
    std::int32_t firstChannel;
    std::int32_t secondChannel;
    std::int32_t firstGroup;
    std::int32_t secondGroup;
};

// These words are explicit inputs, with no inferred configuration defaults.
// channelWord56e4 is the first DWORD of native constructor argument 2.
// ownerWordC4/338/340 are the DWORDs of native arguments 4/5/6, respectively.
// The element array is consumed during creation and is not retained.
struct PamOwnerConfiguration {
    std::int32_t channelCount;
    std::uint32_t channelWord56e4;
    std::uint32_t ownerWordC4;
    std::uint32_t ownerWord338;
    std::uint32_t ownerWord340;
    const PamOwnerElement* elements;
    std::int32_t elementCount;
};

// Creates the native-sized processing state used by the recovered PAM loop and
// its current output path. It owns the 16-byte-aligned owner, T and auxiliary
// buffers, G allocations, the expanded cost table at +0x330, and the inline
// 8192-float lookup at +0x344. It sets the original group metadata and
// owner+0x1B8/+0x28C length tables before publishing success.
//
// Supported configurations have 1..8 channels, 1..8 elements of types 0..3,
// exactly one element mapping for every channel, and at most two channels per
// distinct group value. This is the finite domain supported by RunPamLoop.
//
// T/auxiliary/G payloads retain the native constructor's initialization scope:
// only G+0x56E4 and G+0x6458 are initialized here. The recovered per-frame
// channel initializer must produce frame data before its consumers run.
//
// Uses the host C++ allocation policy. Returns 0 on success, -8 for a null output
// slot, -6 for an unsupported configuration, and -9 on allocation failure.
// Writes the output slot only on success; releases all partial allocations on
// failure. It does not create native error objects or install a vtable.
std::int32_t CreateOwnedPamState(
    OwnedPamState** outState, const PamOwnerConfiguration& configuration) noexcept;

// The pointer remains valid until destruction. The owner includes the native
// resource tables, group metadata, control tables, expanded cost table pointer,
// and 8192-float lookup. Resource pointers and constructor-produced table storage
// must not be replaced. Mutable per-frame fields can be used by recovered
// processing functions. Null state returns null.
void* GetOwnedPamOwner(OwnedPamState* state) noexcept;
const void* GetOwnedPamOwner(const OwnedPamState* state) noexcept;

// Releases G, T, auxiliary buffers and owner using private ownership records;
// E is an interior view and is never freed separately. Null is a no-op.
// No general Reset operation is asserted by this processing-state subset.
void DestroyOwnedPamState(OwnedPamState* state) noexcept;

}  // namespace catb::aac::recovered

#endif
