#include "spectral_codes.h"

#include "bit_writer.h"

#include <cstddef>

namespace catb::aac::recovered {

static_assert(sizeof(void*) == 8, "recovered AAC spectral codes require x64");
static_assert(sizeof(unsigned short) == 2, "spectral code words require 16 bits");
static_assert(sizeof(short) == 2, "spectral length high fields require 16 bits");
static_assert(sizeof(unsigned int) == 4, "spectral code arithmetic requires 32-bit unsigned int");
static_assert(sizeof(int) == 4, "spectral sample arithmetic requires 32-bit int");
static_assert(sizeof(long long) == 8, "spectral table indices require 64-bit long long");
static_assert(offsetof(SpectralCodeLengthPair, low) == 0);
static_assert(offsetof(SpectralCodeLengthPair, high) == 2);
static_assert(sizeof(SpectralCodeLengthPair) == 4);

void EncodeTupleCodes(
    const int* samples,
    int sampleCount,
    int codebookTag,
    void* bitStream,
    const SpectralCodeTableBindings& tables)
{
    struct SignBits {
        unsigned bits;
        int count;
    };

    const auto quadIndex = [](const int *tuple) -> long long {
        return ((static_cast<long long>(tuple[0]) * 3 + tuple[1]) * 3 + tuple[2]) * 3 + tuple[3];
    };

    const auto splitSigns = [](const int *tuple, int width, int *magnitudes) -> SignBits {
        SignBits sign;
        sign.bits = 0u;
        sign.count = 0;
        for (int component = 0; component < width; ++component) {
            int value = tuple[component];
            if (value != 0) {
                sign.bits *= 2u;
                ++sign.count;
                if (value < 0) {
                    sign.bits |= 1u;
                    value = static_cast<int>(0u - static_cast<unsigned>(value));
                }
            }
            magnitudes[component] = value;
        }
        return sign;
    };

    const auto writeEscapedMagnitude = [&](int magnitude) {
        if (magnitude < 0x10) {
            return;
        }
        int shifted = magnitude >> 1;
        unsigned mask = 1u;
        int extra = 0;
        while (shifted >= 0x10 && extra < 8) {
            WritePackedBitsWithFeedback(bitStream, 1u, 1);
            ++extra;
            mask = (mask << 1) | (mask >> 31);
            shifted >>= 1;
        }
        WritePackedBitsWithFeedback(bitStream, 0u, 1);
        mask = (mask << 4) | (mask >> 28);
        WritePackedBitsWithFeedback(bitStream, static_cast<unsigned>(magnitude) - mask, extra + 4);
    };

    switch (codebookTag) {
    case 1:
        for (long long position = 0; position < sampleCount; position += 4) {
            const long long index = quadIndex(samples + position);
            WritePackedBitsWithFeedback(bitStream, tables.quadCodes[index], tables.quadLengths[index].high);
        }
        break;

    case 2:
        for (long long position = 0; position < sampleCount; position += 4) {
            const long long index = quadIndex(samples + position);
            WritePackedBitsWithFeedback(bitStream, tables.quadCodesAlt[index], tables.quadLengths[index].low);
        }
        break;

    case 3:
        for (long long position = 0; position < sampleCount; position += 4) {
            int magnitudes[4];
            const SignBits sign = splitSigns(samples + position, 4, magnitudes);
            const long long index = quadIndex(magnitudes);
            WritePackedBitsWithFeedback(bitStream, tables.quadMagnitudeCodes[index], tables.quadMagnitudeLengths[index].high);
            WritePackedBitsWithFeedback(bitStream, sign.bits, sign.count);
        }
        break;

    case 4:
        for (long long position = 0; position < sampleCount; position += 4) {
            int magnitudes[4];
            const SignBits sign = splitSigns(samples + position, 4, magnitudes);
            const long long index = quadIndex(magnitudes);
            WritePackedBitsWithFeedback(bitStream, tables.quadMagnitudeCodesAlt[index], tables.quadMagnitudeLengths[index].low);
            WritePackedBitsWithFeedback(bitStream, sign.bits, sign.count);
        }
        break;

    case 5:
        for (long long position = 0; position < sampleCount; position += 2) {
            const long long index = static_cast<long long>(samples[position]) * 9 + samples[position + 1];
            WritePackedBitsWithFeedback(bitStream, tables.pairCodes[index], tables.pairLengths[index].high);
        }
        break;

    case 6:
        for (long long position = 0; position < sampleCount; position += 2) {
            const long long index = static_cast<long long>(samples[position]) * 9 + samples[position + 1];
            WritePackedBitsWithFeedback(bitStream, tables.pairCodesAlt[index], tables.pairLengths[index].low);
        }
        break;

    case 7:
        for (long long position = 0; position < sampleCount; position += 2) {
            int magnitudes[2];
            const SignBits sign = splitSigns(samples + position, 2, magnitudes);
            const long long index = static_cast<long long>(magnitudes[0]) * 8 + magnitudes[1];
            WritePackedBitsWithFeedback(bitStream, tables.pairMagnitudeCodes[index], tables.pairMagnitudeLengths[index].high);
            WritePackedBitsWithFeedback(bitStream, sign.bits, sign.count);
        }
        break;

    case 8:
        for (long long position = 0; position < sampleCount; position += 2) {
            int magnitudes[2];
            const SignBits sign = splitSigns(samples + position, 2, magnitudes);
            const long long index = static_cast<long long>(magnitudes[0]) * 8 + magnitudes[1];
            WritePackedBitsWithFeedback(bitStream, tables.pairMagnitudeCodesAlt[index], tables.pairMagnitudeLengths[index].low);
            WritePackedBitsWithFeedback(bitStream, sign.bits, sign.count);
        }
        break;

    case 9:
        for (long long position = 0; position < sampleCount; position += 2) {
            int magnitudes[2];
            const SignBits sign = splitSigns(samples + position, 2, magnitudes);
            const long long index = static_cast<long long>(magnitudes[0]) * 13 + magnitudes[1];
            WritePackedBitsWithFeedback(bitStream, tables.pairMagnitude13Codes[index], tables.pairMagnitude13Lengths[index].high);
            WritePackedBitsWithFeedback(bitStream, sign.bits, sign.count);
        }
        break;

    case 10:
        for (long long position = 0; position < sampleCount; position += 2) {
            int magnitudes[2];
            const SignBits sign = splitSigns(samples + position, 2, magnitudes);
            const long long index = static_cast<long long>(magnitudes[0]) * 13 + magnitudes[1];
            WritePackedBitsWithFeedback(bitStream, tables.pairMagnitude13CodesAlt[index], tables.pairMagnitude13Lengths[index].low);
            WritePackedBitsWithFeedback(bitStream, sign.bits, sign.count);
        }
        break;

    case 11:
        for (long long position = 0; position < sampleCount; position += 2) {
            int magnitudes[2];
            const SignBits sign = splitSigns(samples + position, 2, magnitudes);

            const int clamped0 = magnitudes[0] < 0x10 ? magnitudes[0] : 0x10;
            const int clamped1 = magnitudes[1] < 0x10 ? magnitudes[1] : 0x10;
            const long long index = static_cast<long long>(clamped0) * 0x11 + clamped1;

            WritePackedBitsWithFeedback(bitStream, tables.escapeCodes[index], tables.escapeLengths[index]);
            WritePackedBitsWithFeedback(bitStream, sign.bits, sign.count);

            writeEscapedMagnitude(magnitudes[0]);
            writeEscapedMagnitude(magnitudes[1]);
        }
        break;
    }
}

}  // namespace catb::aac::recovered
