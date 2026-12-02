#ifndef CATB_AAC_RECOVERED_PSYCHOACOUSTIC_STORAGE_H
#define CATB_AAC_RECOVERED_PSYCHOACOUSTIC_STORAGE_H

#include <cstdint>

namespace catb::aac::recovered {

struct OwnedPsychoacousticStorage;

struct PsychoacousticChannelSources {
    float* longSource;       // Native channel+1E0 pointee
    float** shortSources;    // Native channel+1E8 eight-pointer array
};

// Recovers the 3EE770 workspace and 3EFF90 block-buffer construction after
// InitializePamModelTables has populated the existing 0x1C8 parameter object.
// Parameters+28/+2C/+30 supply the partition, long-band and short-band counts;
// parameters+A0/A8 supply the actual initial history rows. The object and its
// parameter arrays remain caller-owned and must outlive this storage.
//
// Controlled processing domain: 1024/128, 1..8 channels, partitions 1..1024,
// long bands 1..52, short bands 1..15. Parameters+1B8 must initially be null.
// The longSource/shortSources bindings come from channel+1E0/+1E8 as in
// 3D3830; this owner neither allocates nor clears those channel buffers.
//
// Returns 0 on success, -8 for a null output slot, -6 for invalid dimensions,
// missing required parameter/source pointers or an existing workspace, and -9
// for host allocation failure. Only success publishes the owner and +1B8.
std::int32_t CreateOwnedPsychoacousticStorage(
    OwnedPsychoacousticStorage** out,
    void* parameters,
    const PsychoacousticChannelSources* sources,
    std::uint32_t channelCount) noexcept;

// Returns the native-compatible 0xD90 block view, including all sub-buffers and
// initialized three-row history objects. An invalid owner/index returns null.
void* GetOwnedPsychoacousticBlockState(
    OwnedPsychoacousticStorage* owner, std::uint32_t channelIndex) noexcept;
const void* GetOwnedPsychoacousticBlockState(
    const OwnedPsychoacousticStorage* owner, std::uint32_t channelIndex) noexcept;

// Clears parameters+1B8 if it still names this owner's workspace, then releases
// its own buffers and histories. It never frees the parameters or channels.
void DestroyOwnedPsychoacousticStorage(
    OwnedPsychoacousticStorage* owner) noexcept;

// Actual 411F70 / 411FF0 operations on the 0x20-byte history layout. They rotate
// row pointers from the end, copy/clear the new first row, saturate filled depth,
// and return 1. As in the original, positive capacity and valid buffers are
// required; these operations do not add a missing-state or zero-capacity policy.
std::uint64_t PushPsychoacousticHistory(
    void* history, const float* source) noexcept;
std::uint64_t PushZeroPsychoacousticHistory(void* history) noexcept;

}  // namespace catb::aac::recovered

#endif
