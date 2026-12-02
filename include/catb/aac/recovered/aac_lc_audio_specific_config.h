#ifndef CATB_AAC_RECOVERED_AAC_LC_AUDIO_SPECIFIC_CONFIG_H
#define CATB_AAC_RECOVERED_AAC_LC_AUDIO_SPECIFIC_CONFIG_H

#include <cstddef>
#include <cstdint>

namespace catb::aac::recovered {

// Writes a two-byte ASC for indexed rates, or five bytes with an explicit
// 24-bit frequency for other representable rates. Supports AAC-LC mono/stereo.
bool BuildAacLcAudioSpecificConfig(
    std::uint32_t sampleRate,
    std::uint32_t channelCount,
    std::uint8_t* output,
    std::size_t outputCapacity,
    std::size_t* bytesWritten) noexcept;

// Writes a QuickTime/MPEG-4 ESDS cookie with zero initial bitrate fields.
// The sink can replace those fields with measured rates at finalization.
bool BuildAacLcEsdsMagicCookie(
    std::uint32_t sampleRate,
    std::uint32_t channelCount,
    std::uint8_t* output,
    std::size_t outputCapacity,
    std::size_t* bytesWritten) noexcept;

}  // namespace catb::aac::recovered

#endif
