#ifndef CATB_AAC_RECOVERED_PAM_COMMIT_H
#define CATB_AAC_RECOVERED_PAM_COMMIT_H

#include <cstddef>
#include <cstdint>

namespace catb::aac::recovered {

inline constexpr std::size_t kPamCommitGroupStride = 0x44;
inline constexpr std::size_t kPamCommitGroupTableBytes = 0x2798;
inline constexpr std::size_t kPamEncodingGroupTableOffset = 0x980;

struct PamCommitGroupTablePrefix {
    std::uint8_t reserved00[0x10];
    std::int32_t groupCount;
};

struct PamCommitGroupRecordPrefix {
    std::int32_t tag;
    std::int32_t firstValueIndex;
    std::int32_t valueCount;
    std::uint8_t reserved0c[0x38];
};

// Recovered from 0x18040B180. groupTable has the prefix above and entries at
// +0x14 with 0x44-byte stride; pamValues and scaleAnchor map to G+0x6460 and
// G+0x6450. Arithmetic retains the native low-32-bit wrap and signed ranges.
// The anchor value is read at the first index of the first nonzero tag whose
// unsigned tag-14 value exceeds 1 (excluding tags 14/15). The adjustment loop
// intentionally uses the same unsigned predicate without the nonzero check,
// which includes tag 0, and reloads each entry's start/count as samples change.
void NormalizePamCommitScales(
    const void* groupTable,
    std::int32_t* pamValues,
    std::int32_t* scaleAnchor) noexcept;

// Mirrors the parent commit's memmove from channel +0x6460 to +0x6090. The
// caller supplies the original byte count; this function does not infer units.
void SnapshotPamCommitValues(void* channelState, std::size_t byteCount) noexcept;

// Mirrors the shared-output publication after the channel commit: copy the raw
// +0x3C8 DWORD to +0x3D0, set the two observed encoder-context pointers, then
// memmove exactly 0x2798 bytes of group metadata to encoding +0x980. This does
// not populate encoding +0x08 or +0x5BC scale-factor arrays.
void PublishPamGroupMetadata(
    const void* groupTable,
    void* encodingState,
    const void* encoderContext) noexcept;

static_assert(offsetof(PamCommitGroupTablePrefix, groupCount) == 0x10);
static_assert(sizeof(PamCommitGroupTablePrefix) == 0x14);
static_assert(sizeof(PamCommitGroupRecordPrefix) == kPamCommitGroupStride);
static_assert(offsetof(PamCommitGroupRecordPrefix, firstValueIndex) == 0x04);
static_assert(offsetof(PamCommitGroupRecordPrefix, valueCount) == 0x08);

}  // namespace catb::aac::recovered

#endif
