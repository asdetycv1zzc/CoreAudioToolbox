#ifndef CATB_AAC_RECOVERED_BIT_STREAM_OPERATIONS_H
#define CATB_AAC_RECOVERED_BIT_STREAM_OPERATIONS_H

#include <cstdint>

namespace catb::aac::recovered {

struct FrameAssemblyBindings;

// Original 0x1803F3730: clears ceil(chunkEnd/32) backing words, both cursors,
// feedbackRemaining and the feedback-enable byte, retaining capacity/polynomials.
// The capacity must describe the actual allocated buffer.
void ResetBitStreamWriter(void* bitStream) noexcept;

std::int32_t GetBitStreamBitPosition(void* bitStream);
std::uint16_t GetBitStreamHeaderBitPosition(void* bitStream);
// Original 3F37A0 wrapped seek; chunkEnd must be positive. The original
// low32 additions/subtractions and repeated capacity reloads are retained.
void MoveBitStreamBitPosition(void* bitStream, std::int32_t bitDelta);
std::uint32_t ReadBitStreamBits(void* reader, std::int32_t requestedBits);
void AdvanceBitStreamElement(void* bitStream);
std::int32_t WritePaddedBitChunk(
    void* destination, void* sourceReader, std::int32_t remainingBits);
void WriteReservoirFillPattern(
    void* bitStream, std::int32_t byteCount, std::int32_t* reservoirFillBits);

void BindRecoveredBitStreamOperations(FrameAssemblyBindings& bindings);

}  // namespace catb::aac::recovered

#endif
