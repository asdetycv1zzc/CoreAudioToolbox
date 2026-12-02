#ifndef CATB_AAC_RECOVERED_GROUPED_SPECTRAL_H
#define CATB_AAC_RECOVERED_GROUPED_SPECTRAL_H

#include "spectral_codes.h"

namespace catb::aac::recovered {

// Original 0x1803ecf50. records has 0x28-byte entries with signed DWORD
// sample index/count at +0/+4. groupTable has a signed DWORD group count
// at +0x10 and 0x44-byte entries at +0x14 with tag/first/count at +0/+4/+8.
// Storage remains caller-owned and may overlap the bitstream. Group count,
// group bounds, and tag are reloaded after emissions, in recovered order.
// No complete encoder, record producer, bounds checks, or special-tag writer
// is supplied. All sample and table accesses must remain in valid storage.
void ForEachGroupedRecord(
    void* records, void* groupTable, int* targets, void* bitStream,
    const SpectralCodeTableBindings& tables);

}  // namespace catb::aac::recovered

#endif
