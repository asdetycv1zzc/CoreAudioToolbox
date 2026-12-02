#ifndef CATB_AAC_RECOVERED_BIT_WRITER_H
#define CATB_AAC_RECOVERED_BIT_WRITER_H

#include <cstddef>

namespace catb::aac::recovered {

struct BitWriterState {
    unsigned int* words;
    unsigned char reserved08[4];
    int bitPosition;
    int chunkEnd;
    unsigned char reserved14[4];
    int feedbackRemaining;
    unsigned short feedbackState;
    unsigned short feedbackTaps;
    unsigned short feedbackPoly;
    unsigned char reserved22[2];
};

static_assert(sizeof(void*) == 8, "recovered AAC bit writer requires x64");
static_assert(sizeof(unsigned int) == 4, "recovered AAC bit writer requires 32-bit unsigned int");
static_assert(sizeof(int) == 4, "recovered AAC bit writer requires 32-bit int");
static_assert(offsetof(BitWriterState, words) == 0x00);
static_assert(offsetof(BitWriterState, bitPosition) == 0x0C);
static_assert(offsetof(BitWriterState, chunkEnd) == 0x10);
static_assert(offsetof(BitWriterState, feedbackRemaining) == 0x18);
static_assert(offsetof(BitWriterState, feedbackState) == 0x1C);
static_assert(offsetof(BitWriterState, feedbackTaps) == 0x1E);
static_assert(offsetof(BitWriterState, feedbackPoly) == 0x20);
static_assert(sizeof(BitWriterState) == 0x28);

using AlignmentErrorFactory = void* (*)(const char* fileName, int line,
                                         const char* functionName, const char* format, ...);

// Original 0x1803F3960. When byte +0x14 is nonzero, stores value at +0x18.
// This sets feedback state; it does not emit or reserve bits.
void SetBitWriterValueIfEnabled(void* streamObject, unsigned int value);
void AdvanceMaskedState(BitWriterState* state);
void* WriteBitstreamAlignmentPadding(
    void* encoderState,
    void* bitStream,
    AlignmentErrorFactory errorFactory);
bool WritePackedBitsWithFeedback(void* streamObject, unsigned int value, int count);

}  // namespace catb::aac::recovered

#endif
