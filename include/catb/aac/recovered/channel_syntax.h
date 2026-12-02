#ifndef CATB_AAC_RECOVERED_CHANNEL_SYNTAX_H
#define CATB_AAC_RECOVERED_CHANNEL_SYNTAX_H

#include <cstdint>

namespace catb::aac::recovered {

// ECD20 uses one codeword table at effective base 0x18063EED0 and one runtime
// length table. The pointer at 0x1807F8B30 resolves to 0x18063D8E0; adding the
// native 0xF0 index bias gives the delta-zero length entry at 0x18063D9D0. Each
// supplied pointer is the entry for delta zero. Every signed delta must remain
// in both bound arrays; no logical table extent is inferred here.
struct ScaleFactorDeltaTableBindings {
    const unsigned short* codewordHalfwordsAtDeltaZero;
    const int* bitLengthsAtDeltaZero;
};

// Binds captured codewords and the explicitly supplied runtime bit-length table.
// No fallback or code-length values are synthesized.
ScaleFactorDeltaTableBindings NativeScaleFactorDeltaCodewordBindings(
    const int* bitLengthsAtDeltaZero) noexcept;

// Binds the observed static pointer target at 0x18063D8E0 to its exact
// 121-DWORD capture, with delta zero at entry 60. Supported captured delta
// indices are -60..60; this is a storage range, not a proof of the complete
// encoder input domain or all possible runtime pointer replacements.
const ScaleFactorDeltaTableBindings& NativeScaleFactorDeltaTables() noexcept;
void WriteScaleFactorDeltaCode(
    int delta, void* bitStream, const ScaleFactorDeltaTableBindings& tables);

// Mirrors 0x1803EC770. channelState offsets: sequence +0x56E8, shape +0x56EC,
// group count +0x56F0 and window-group lengths +0x4400. windowCodingInfo +8
// supplies the maxSfb value. Writes all fields through the native bit writer.
void WriteWindowInformation(
    const void* channelState,
    const void* windowCodingInfo,
    void* bitStream);

// Mirrors 0x1803ECE70. sectionTable contains sequence code at +0, group count
// at +0x10, and 0x44-byte group entries at +0x14 (codebook +0, section length
// +8). Section lengths use the observed 5-bit / 3-bit escape runs.
void WriteSectionData(const void* sectionTable, void* bitStream);

// Mirrors 0x1803ECD20. groupTable uses the layout documented above; channelState
// has ordinary scale-factor values at +8 and special 14/15 values at +0x5BC.
// Deltas retain separate previous-value accumulators for those two paths.
void WriteScaleFactorDeltas(
    const void* groupTable,
    const void* channelState,
    void* bitStream,
    const ScaleFactorDeltaTableBindings& tables);

}  // namespace catb::aac::recovered

#endif
