#include "bit_writer.h"

#include <cstring>

namespace catb::aac::recovered {

void SetBitWriterValueIfEnabled(void* const streamObject, const unsigned int value)
{
    auto* const bytes = static_cast<unsigned char*>(streamObject);
    if (bytes[0x14] != 0)
        std::memcpy(bytes + 0x18, &value, sizeof(value));
}

void AdvanceMaskedState(BitWriterState* const stream)
{
    int remainingIterations = stream->feedbackRemaining;

    if (remainingIterations > 0)
    {
        unsigned short state = stream->feedbackState;
        const unsigned short stateMask = stream->feedbackTaps;

        do
        {
            unsigned short shiftedState = static_cast<unsigned short>(state + state);

            if ((state & stateMask) != 0)
                shiftedState = static_cast<unsigned short>(shiftedState ^ stream->feedbackPoly);

            state = shiftedState;
            --remainingIterations;
        } while (remainingIterations != 0);

        stream->feedbackState = state;
    }

    stream->feedbackRemaining = 0;
}

void* WriteBitstreamAlignmentPadding(
    void* const encoderState,
    void* const bitStream,
    const AlignmentErrorFactory errorFactory)
{
    const auto* const bytes = static_cast<const unsigned char*>(encoderState);
    int currentBits;
    int targetBits;
    std::memcpy(&currentBits, bytes + 0x3D0, sizeof(currentBits));
    std::memcpy(&targetBits, bytes + 0x3D4, sizeof(targetBits));
    const unsigned int wrappedBits =
        static_cast<unsigned int>(currentBits) -
        static_cast<unsigned int>(targetBits);
    const int alignmentBits =
        wrappedBits <= 0x7FFFFFFFu
            ? static_cast<int>(wrappedBits)
            : static_cast<int>(static_cast<long long>(wrappedBits) - 0x100000000LL);

    std::memcpy(static_cast<unsigned char*>(encoderState) + 0x3D8,
                &alignmentBits, sizeof(alignmentBits));
    if (alignmentBits >= 8)
    {
        return errorFactory(
            "d:\\bwa\\c21549c5-e2f3-0\\coreaudiowin-50.3\\srcroot\\source\\audiocodecs\\source\\audiocodecs\\codecs\\mpeg4\\aacencoder\\bit_enc.c",
            0x471,
            nullptr,
            "alignment bits >= 8");
    }

    WritePackedBitsWithFeedback(bitStream, 0u, alignmentBits);
    return nullptr;
}

bool WritePackedBitsWithFeedback(void* const streamObject, const unsigned int value, const int count)
{
    BitWriterState* const stream = static_cast<BitWriterState*>(streamObject);

    const int startBit = stream->bitPosition;
    const int feedbackLeft = stream->feedbackRemaining;

    if (count <= 0)
        return true;

    const unsigned int endBit = static_cast<unsigned int>(startBit) + static_cast<unsigned int>(count);
    stream->bitPosition = static_cast<int>(endBit);

    if (feedbackLeft != 0)
    {
        int feedbackCount = count;
        unsigned int feedbackValue = value;

        if (count > feedbackLeft)
        {
            feedbackCount = feedbackLeft;
            feedbackValue = value >> ((static_cast<unsigned int>(count) -
                                       static_cast<unsigned int>(feedbackLeft)) & 31u);
        }

        if (feedbackCount > 0)
        {
            const unsigned short taps = stream->feedbackTaps;
            const unsigned short poly = stream->feedbackPoly;
            const unsigned int bitSel = (static_cast<unsigned int>(feedbackCount) - 1u) & 31u;
            const bool feedbackBit = ((feedbackValue >> bitSel) & 1u) != 0;

            unsigned short state = stream->feedbackState;

            for (int i = 0; i < feedbackCount; ++i)
            {
                const bool tapped = (state & taps) != 0;

                state = static_cast<unsigned short>(state << 1);
                if (tapped != feedbackBit)
                    state = static_cast<unsigned short>(state ^ poly);
            }

            stream->feedbackState = state;
        }

        stream->feedbackRemaining = feedbackLeft - feedbackCount;
    }

    unsigned int* const words = stream->words;

    const unsigned int headShift = (32u - static_cast<unsigned int>(count)) & 31u;
    unsigned int writeMask = 0xFFFFFFFFu << headShift;
    unsigned int packedData = value << headShift;

    const int excess = static_cast<int>(endBit - static_cast<unsigned int>(stream->chunkEnd));
    int pending = count;

    if (excess >= 0)
    {
        const unsigned int keepShift = static_cast<unsigned int>(excess) & 31u;
        const unsigned int tailShift = (static_cast<unsigned int>(count) -
                                        static_cast<unsigned int>(excess)) & 31u;

        stream->bitPosition = excess;
        pending = count - excess;

        words[0] = ((words[0] << keepShift) >> keepShift) | (packedData << tailShift);

        writeMask = writeMask << keepShift;
        packedData = packedData & writeMask;
    }

    const int wordIndex = startBit / 32;
    const int bitOffset = startBit % 32;
    const unsigned int offset = static_cast<unsigned int>(bitOffset) & 31u;
    const int freeBits = 32 - bitOffset;
    unsigned int* const word = words + wordIndex;

    word[0] = (~(writeMask >> offset) & word[0]) | (packedData >> offset);

    if (pending > freeBits)
    {
        const unsigned int freeShift = static_cast<unsigned int>(freeBits) & 31u;

        word[1] = (~(writeMask << freeShift) & word[1]) | (packedData << freeShift);
    }

    return true;
}

}  // namespace catb::aac::recovered
