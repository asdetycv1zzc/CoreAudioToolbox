#ifndef CATB_AAC_RECOVERED_PAM_CHANNEL_PREPARATION_H
#define CATB_AAC_RECOVERED_PAM_CHANNEL_PREPARATION_H

#include "scalar_logarithm.h"

#include <cstdint>

namespace catb::aac::recovered {

// Recovered channel preparation from 0x180408EC0, including the 0x180419990
// record and special-table setup. For mode 20/40 and auxiliarySelector>0,
// magnitude/product uses native packed 41A690; all other routes use the scalar
// double-sqrt path. The auxiliary selector is an explicit binding, independent
// of the central vDSP backend. Field-08 and selected-product maximum reducers
// retain their finite scalar paths. The native predicate on modeWord is
// ((modeWord - 0x20u) & 0xFFFFFFDFu) == 0.
//
// Preconditions for this controlled path: work+0 points to valueCount finite
// floats; valueCount is in [1, 1024]; the descriptor band limit at +0x5C8 is in
// [1, 120] and yields at least one active band; for the packed route source
// padding follows BuildPamMagnitudeSignProductsPacked; every active band count is
// positive and its selected product is finite; descriptor band arrays cover 120
// entries; the row count at +0x5D4 is in [0, 8] and the flag layout covers every
// accessed row/column DWORD; the clear count at +0x5C4 is in [0, 1024].
// logErrorHandler is the typed policy for the original log-error boundary. With
// finite source data the log input is positive and finite whenever called, so
// the handler is not invoked.
void InitializePamChannel(void* channelState, void* workDescriptor,
                          std::int32_t valueCount, std::uint32_t modeWord,
                          ScalarLogErrorHandler logErrorHandler,
                          std::int32_t auxiliarySelector);

}  // namespace catb::aac::recovered

#endif
