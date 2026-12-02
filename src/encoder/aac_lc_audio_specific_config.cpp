#include "aac_lc_audio_specific_config.h"

#include <array>
#include <cstring>

namespace catb::aac::recovered {
namespace {

constexpr std::array<std::uint32_t, 13> kIndexedSampleRates{{
    96000, 88200, 64000, 48000, 44100, 32000, 24000,
    22050, 16000, 12000, 11025, 8000, 7350,
}};

void writeBits(
    std::array<std::uint8_t, 5>* const bytes,
    std::size_t* const bitPosition,
    const std::uint32_t value,
    const std::uint32_t width) noexcept
{
    for (std::uint32_t bit = width; bit != 0; --bit) {
        const std::size_t position = (*bitPosition)++;
        const std::uint8_t valueBit = static_cast<std::uint8_t>(
            (value >> (bit - 1)) & 1u);
        (*bytes)[position / 8] |= static_cast<std::uint8_t>(
            valueBit << (7u - static_cast<unsigned int>(position % 8)));
    }
}

}  // namespace

bool BuildAacLcAudioSpecificConfig(
    const std::uint32_t sampleRate,
    const std::uint32_t channelCount,
    std::uint8_t* const output,
    const std::size_t outputCapacity,
    std::size_t* const bytesWritten) noexcept
{
    if (sampleRate == 0 || sampleRate > 0xFFFFFFu ||
        channelCount < 1 || channelCount > 2 || output == nullptr ||
        bytesWritten == nullptr)
        return false;

    std::uint32_t frequencyIndex = 15;
    for (std::uint32_t i = 0; i < kIndexedSampleRates.size(); ++i) {
        if (kIndexedSampleRates[i] == sampleRate) {
            frequencyIndex = i;
            break;
        }
    }
    const std::size_t requiredBytes = frequencyIndex == 15 ? 5 : 2;
    if (outputCapacity < requiredBytes)
        return false;

    std::array<std::uint8_t, 5> encoded{};
    std::size_t bitPosition = 0;
    writeBits(&encoded, &bitPosition, 2, 5);
    writeBits(&encoded, &bitPosition, frequencyIndex, 4);
    if (frequencyIndex == 15)
        writeBits(&encoded, &bitPosition, sampleRate, 24);
    writeBits(&encoded, &bitPosition, channelCount, 4);
    writeBits(&encoded, &bitPosition, 0, 3);

    std::memcpy(output, encoded.data(), requiredBytes);
    *bytesWritten = requiredBytes;
    return true;
}

bool BuildAacLcEsdsMagicCookie(
    const std::uint32_t sampleRate,
    const std::uint32_t channelCount,
    std::uint8_t* const output,
    const std::size_t outputCapacity,
    std::size_t* const bytesWritten) noexcept
{
    if (output == nullptr || bytesWritten == nullptr)
        return false;

    std::array<std::uint8_t, 5> asc{};
    std::size_t ascBytes = 0;
    if (!BuildAacLcAudioSpecificConfig(
            sampleRate, channelCount, asc.data(), asc.size(), &ascBytes))
        return false;

    const std::size_t ascDescriptorPayload = ascBytes;
    const std::size_t decoderConfigPayload = 13 + 2 + ascDescriptorPayload;
    const std::size_t decoderConfigDescriptor = 2 + decoderConfigPayload;
    const std::size_t esDescriptorPayload = 3 + decoderConfigDescriptor + 3;
    const std::size_t requiredBytes = 2 + esDescriptorPayload;
    if (decoderConfigPayload > 127 || esDescriptorPayload > 127 ||
        outputCapacity < requiredBytes)
        return false;

    std::array<std::uint8_t, 32> cookie{};
    std::size_t cursor = 0;
    cookie[cursor++] = 0x03;
    cookie[cursor++] = static_cast<std::uint8_t>(esDescriptorPayload);
    cookie[cursor++] = 0x00;
    cookie[cursor++] = 0x01;
    cookie[cursor++] = 0x00;
    cookie[cursor++] = 0x04;
    cookie[cursor++] = static_cast<std::uint8_t>(decoderConfigPayload);
    cookie[cursor++] = 0x40;
    cookie[cursor++] = 0x15;
    cursor += 3;
    cursor += 8;
    cookie[cursor++] = 0x05;
    cookie[cursor++] = static_cast<std::uint8_t>(ascBytes);
    std::memcpy(cookie.data() + cursor, asc.data(), ascBytes);
    cursor += ascBytes;
    cookie[cursor++] = 0x06;
    cookie[cursor++] = 0x01;
    cookie[cursor++] = 0x02;

    if (cursor != requiredBytes)
        return false;
    std::memcpy(output, cookie.data(), requiredBytes);
    *bytesWritten = requiredBytes;
    return true;
}

}  // namespace catb::aac::recovered
