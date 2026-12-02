#ifndef CATB_AAC_RECOVERED_PSYCHOACOUSTIC_NATIVE_DATA_H
#define CATB_AAC_RECOVERED_PSYCHOACOUSTIC_NATIVE_DATA_H

#include "psychoacoustic_parameters.h"

namespace catb::aac::recovered {

const PamModelStaticTables& GetNativePamModelStaticTables() noexcept;

struct NativePamSfbHeaderCapture {
    const std::uint8_t* bytes;
    std::size_t byteCount;
};
// The same 24 unmodified header images used by the model lookup, in its
// observed ascending-rate long/short order. No widths or edges are synthesized.
NativePamSfbHeaderCapture GetNativePamSfbHeaderCapture(
    std::size_t headerIndex) noexcept;
const PamModelBandTableView* FindNativePamModelBandTable(
    int frameLength, float sampleRate, int blockType) noexcept;

}  // namespace catb::aac::recovered

#endif
