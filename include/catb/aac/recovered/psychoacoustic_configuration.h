#ifndef CATB_AAC_RECOVERED_PSYCHOACOUSTIC_CONFIGURATION_H
#define CATB_AAC_RECOVERED_PSYCHOACOUSTIC_CONFIGURATION_H

#include <cstddef>
#include <cstdint>

namespace catb::aac::recovered {

struct OwnedPsychoacousticConfiguration;

enum class PsychoacousticConfigurationElementKind : std::uint32_t {
    SingleChannel = 0,
    PairedChannels = 1,
    SingleChannelAlternate = 3,
    Marker = 5,
};

struct PsychoacousticConfigurationElement {
    PsychoacousticConfigurationElementKind kind;
    std::uint32_t reserved04;
    std::uint32_t firstChannel;
    std::uint32_t secondChannel;
};

struct PsychoacousticSelectionInput {
    std::uint32_t tableKey;
    const PsychoacousticConfigurationElement* elements;
    std::uint32_t elementCount;
};

// F9460 argument positions remain raw at this layer. The AAC configuration
// mapper supplies rawArgument4 as frame target/channel count; other callers may
// still provide an opaque DWORD. rawArgument5 remains uninterpreted here.
struct PsychoacousticConfigurationInput {
    std::int32_t frameLength;
    float sampleRate;
    std::uint32_t rawArgument4;
    std::uint32_t rawArgument5;
    const PsychoacousticSelectionInput* selection;
    std::uint32_t rawArgument7;
    std::uint16_t rawArgument8;
    std::uint32_t rawArgument9;
    std::uint32_t rawArgument10;
    std::uint8_t rawArgument11;
    std::uint8_t rawArgument12;
    std::uint32_t channelCount;
};

struct PsychoacousticSfbHeaderView {
    const std::uint8_t* nativeBytes;
    std::uint32_t byteCount;
    std::uint32_t sampleRateBits;
    std::uint16_t transformLength;
    std::uint16_t bandCount;
    std::uint16_t edgeCount;
    std::uint16_t blockType;
};

struct PsychoacousticWindowPlanView {
    const PsychoacousticSfbHeaderView* sfbHeader;
    const float* coefficients;
    std::uint32_t coefficientCount;
};

// Builds the observed F9460 configuration for frame length 1024, one or two
// channels, and one of the twelve captured IEEE-754 sample-rate values. The
// native block selectors are long=0 and short=2. The factory supports the
// observed param10 >= 2 branch; param10 < 2 reaches the unimplemented gain tail
// and is rejected instead of fabricating its fields. rawArgument4 remains an
// uninterpreted DWORD. The returned owner keeps the 0x1D8 native image, the
// zeroed 0x1C8 auxiliary allocation, SFB bytes, window plans and coefficients
// stable until DestroyOwnedPsychoacousticConfiguration.
//
// Returns 0 on success, -8 for a null output slot, -6 for unsupported or
// malformed input, and -9 for allocation failure. On failure, *out is null.
std::int32_t CreateOwnedPsychoacousticConfiguration(
    OwnedPsychoacousticConfiguration** out,
    const PsychoacousticConfigurationInput& input) noexcept;

void DestroyOwnedPsychoacousticConfiguration(
    OwnedPsychoacousticConfiguration* owner) noexcept;

// Native-compatible 0x1C8 zero-initialized parameter object consumed directly
// by InitializeOwnedPsychoacousticParameters and CreateOwnedPsychoacousticStorage.
void* GetNativePsychoacousticParameters(
    OwnedPsychoacousticConfiguration* owner) noexcept;
const void* GetNativePsychoacousticParameters(
    const OwnedPsychoacousticConfiguration* owner) noexcept;

// Native-compatible 0x1D8 F9460 configuration image and 0x30 channel record.
void* GetNativePsychoacousticConfiguration(
    OwnedPsychoacousticConfiguration* owner) noexcept;
const void* GetNativePsychoacousticConfiguration(
    const OwnedPsychoacousticConfiguration* owner) noexcept;
void* GetNativePsychoacousticChannelRecord(
    OwnedPsychoacousticConfiguration* owner,
    std::uint32_t channelIndex) noexcept;
const void* GetNativePsychoacousticChannelRecord(
    const OwnedPsychoacousticConfiguration* owner,
    std::uint32_t channelIndex) noexcept;

// blockType must be the native value 0 (long) or 2 (short). A skipped short
// initialization has no short view. The returned views and raw header bytes are
// owned by, and stable for the lifetime of, the configuration owner.
const PsychoacousticSfbHeaderView* GetPsychoacousticChannelSfbHeader(
    const OwnedPsychoacousticConfiguration* owner,
    std::uint32_t channelIndex, std::uint16_t blockType) noexcept;
const PsychoacousticWindowPlanView* GetPsychoacousticChannelWindowPlan(
    const OwnedPsychoacousticConfiguration* owner,
    std::uint32_t channelIndex, std::uint16_t blockType) noexcept;

std::uint16_t GetPsychoacousticSfbBandWidth(
    const PsychoacousticSfbHeaderView* view,
    std::uint32_t bandIndex) noexcept;
std::uint16_t GetPsychoacousticSfbBoundary(
    const PsychoacousticSfbHeaderView* view,
    std::uint32_t edgeIndex) noexcept;

}  // namespace catb::aac::recovered

#endif
