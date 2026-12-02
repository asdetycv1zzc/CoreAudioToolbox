#include "adts_header.h"

#include "bit_stream_operations.h"
#include "bit_writer.h"

namespace catb::aac::recovered {

void* WriteAdtsHeader(
    void* bitStream, std::uint32_t frameLength, std::uint32_t blocksInFrame,
    std::uint32_t bufferFullness, std::uint32_t profile,
    std::uint32_t channelConfiguration, std::uint32_t samplingFrequencyIndex,
    bool crcPresent, std::uint32_t crc, bool privateBit, bool originalCopy,
    bool home, bool copyrightIdentificationStart, void* copyrightBitSource,
    EncoderErrorFactory createError)
{
    if (blocksInFrame - 1u >= 4u) {
        return createError(
            "d:\\bwa\\c21549c5-e2f3-0\\coreaudiowin-50.3\\srcroot\\source\\audiocodecs\\source\\audiocodecs\\codecs\\mpeg4\\aacencoder\\bit_aac.c",
            0x120, nullptr, "wrong number of blocks in frame");
    }

    (void)WritePackedBitsWithFeedback(bitStream, 0xfffu, 12);
    (void)WritePackedBitsWithFeedback(bitStream, 1, 1);
    (void)WritePackedBitsWithFeedback(bitStream, 0, 2);
    (void)WritePackedBitsWithFeedback(bitStream, !crcPresent, 1);
    (void)WritePackedBitsWithFeedback(bitStream, profile, 2);
    (void)WritePackedBitsWithFeedback(bitStream, samplingFrequencyIndex, 4);
    (void)WritePackedBitsWithFeedback(bitStream, privateBit, 1);
    (void)WritePackedBitsWithFeedback(bitStream, channelConfiguration, 3);
    (void)WritePackedBitsWithFeedback(bitStream, originalCopy, 1);
    (void)WritePackedBitsWithFeedback(bitStream, home, 1);
    std::int32_t copyrightWidth = 1;
    if (copyrightBitSource == nullptr) {
        copyrightWidth = 2;
    } else {
        const std::uint32_t bit = ReadBitStreamBits(copyrightBitSource, 1);
        (void)WritePackedBitsWithFeedback(bitStream, bit, 1);
    }
    (void)WritePackedBitsWithFeedback(
        bitStream, copyrightBitSource != nullptr && copyrightIdentificationStart,
        copyrightWidth);
    (void)WritePackedBitsWithFeedback(bitStream, frameLength, 13);
    (void)WritePackedBitsWithFeedback(bitStream, bufferFullness, 11);
    (void)WritePackedBitsWithFeedback(bitStream, blocksInFrame - 1u, 2);
    if (crcPresent)
        (void)WritePackedBitsWithFeedback(bitStream, crc, 16);
    return nullptr;
}

}  // namespace catb::aac::recovered
