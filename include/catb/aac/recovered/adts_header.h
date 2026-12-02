#ifndef CATB_AAC_RECOVERED_ADTS_HEADER_H
#define CATB_AAC_RECOVERED_ADTS_HEADER_H

#include "encoder_flow.h"

#include <cstdint>

namespace catb::aac::recovered {

// Original 3EC590, preserving field order, the 1..4 raw-block check, the
// optional source-bit read and optional 16-bit CRC. The error factory supplies
// the host error object policy; bit reading/writing use recovered algorithms.
// Fields other than blocksInFrame retain the native writer's raw-width rules.
void* WriteAdtsHeader(
    void* bitStream, std::uint32_t frameLength, std::uint32_t blocksInFrame,
    std::uint32_t bufferFullness, std::uint32_t profile,
    std::uint32_t channelConfiguration, std::uint32_t samplingFrequencyIndex,
    bool crcPresent, std::uint32_t crc, bool privateBit, bool originalCopy,
    bool home, bool copyrightIdentificationStart, void* copyrightBitSource,
    EncoderErrorFactory createError);

}  // namespace catb::aac::recovered

#endif
