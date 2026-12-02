#ifndef CATB_AAC_RECOVERED_TNS_STATE_H
#define CATB_AAC_RECOVERED_TNS_STATE_H

#include "frame_assembly.h"

#include <cstddef>
#include <cstdint>

namespace catb::aac::recovered {

inline constexpr std::size_t kTnsChannelNativeBytes = 0x15F0;
inline constexpr std::size_t kTnsChannelParameterBytes = 0x48;
inline constexpr std::size_t kTnsChannelSetupBytes = 0x0C;
inline constexpr std::size_t kTnsChannelWindowOffset = 0x10;
inline constexpr std::size_t kTnsChannelWindowStride = 0xE0;
inline constexpr std::size_t kTnsChannelMaximumWindows = 8;

struct TnsChannelBandLimitRecord {
    std::int32_t sampleRate;
    std::int32_t longBandLimit;
    std::int32_t shortBandLimit;
};
static_assert(sizeof(TnsChannelBandLimitRecord) == 0x0C);

struct TnsChannelBandLimitTable {
    std::int32_t frameLength;
    std::uint32_t recordCount;
    const TnsChannelBandLimitRecord* records;
};
static_assert(sizeof(TnsChannelBandLimitTable) == 0x10);

// The templates preserve all 18 native DWORDs, including float bit patterns.
// The three table descriptors retain native lookup order and complete records.
struct TnsChannelStaticData {
    const std::uint32_t* longParameterWords;
    const std::uint32_t* shortParameterWords;
    std::size_t parameterWordCount;
    const TnsChannelBandLimitTable* bandLimitTables;
    std::size_t bandLimitTableCount;
};

const TnsChannelStaticData& GetNativeTnsChannelStaticData() noexcept;

// 3E4AC0 passes the float sample rate through CVTTSS2SI as 400190 argument 2.
// The remaining DWORDs correspond to 400190 arguments 3, 4, 5 and 6. Their
// native roles are kept explicit; rawProfileWord is not an AAC AOT mapping.
struct TnsChannelStateParameters {
    float sampleRate;
    std::int32_t bitRate;
    std::int32_t layoutWord0;
    std::int32_t rawProfileWord;
    std::int32_t frameLength;
    FrameAssemblyErrorFactory createError;
};

struct OwnedTnsChannelState;

// Recovered 400190/400900 for N=1024, raw profile 2/0x17/0x27 and the twelve
// captured native sample rates; bitrate 4000..320000, layoutWord0 0..10.
// Uses complete captured native data and runtime-zero numerical kernels
// internally. Caller supplies a valid error factory returning nonnull errors.
// *out changes only on success; failed construction releases this owner's
// allocations. Windows and +0x790 planes become readable after frame analysis.
void* CreateOwnedTnsChannelState(
    OwnedTnsChannelState** out,
    const TnsChannelStateParameters& parameters) noexcept;

// Mutable, 16-byte-aligned 0x15F0 view for core+0x50 and TNS frame processing.
// +0x710/+0x718 own stable 0x48 parameter objects, +0x720 owns the stable 0x0C
// setup object. Runtime processing may update the main image but must not
// replace, free or resize these pointers. The view is valid until destruction.
// Per-frame filter records, window metadata and +0x790 output planes are
// produced by the actual TNS runtime; the constructor does not suppress flags.
void* GetOwnedTnsChannelNativeView(OwnedTnsChannelState* owner) noexcept;
const void* GetOwnedTnsChannelNativeView(
    const OwnedTnsChannelState* owner) noexcept;

void DestroyOwnedTnsChannelState(OwnedTnsChannelState* owner) noexcept;

}  // namespace catb::aac::recovered

#endif
