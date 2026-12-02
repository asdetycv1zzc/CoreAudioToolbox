#ifndef CATB_AAC_RECOVERED_PAM_SCALE_CONTROL_H
#define CATB_AAC_RECOVERED_PAM_SCALE_CONTROL_H

#include "scalar_logarithm.h"

#include <cstdint>

namespace catb::aac::recovered {

// Original 40A6E0: a signed-exponent / seven-mantissa-bit table transform.
// It retains the target's finite table result for zero and raw-bit treatment
// of negative/subnormal/NaN inputs. It is distinct from scalar 606270 log.
// Reads and writes proceed forwards, including when the buffers overlap.
void ComputePamScaleSeedLogarithms(const float* source, float* destination,
                                   std::int32_t count) noexcept;

// Original 4091A0, with an explicit host error policy for the scalar logarithm.
// Each native row contributes at most 52 ordinary entries; the raw G layout and
// all indexed sample arrays must be valid. CPU-selector-zero DSP operations are
// selected explicitly; the original ignored statuses remain ignored.
void PreparePamScaleAnchors(std::int32_t channelCount, void* const* channels,
                            std::uint32_t mode, ScalarLogErrorHandler logError);

// Original 409C10 and 409E50. The latter's third native argument is retained;
// RunPamLoop reaches it with increment=4 and offset=0 and consumes only AL.
std::int32_t ComputePamSlotBudgetLimit(void* channel,
                                      ScalarLogErrorHandler logError);
std::uint32_t AdjustPamExhaustedChannel(void* channel, std::int32_t increment,
                                       std::int32_t offset,
                                       ScalarLogErrorHandler logError);

// Original 40A0D0 and 40ACC0. The difference-adjustment scan explicitly selects
// the scalar min/max path, retains the 500-pass bound and reloads cells after
// each value-limit calculation. All integer arithmetic wraps at 32 bits.
std::int32_t ComputePamValueLimit(const void* encodingView, const void* record,
                                  unsigned char direction, std::uint32_t mode,
                                  ScalarLogErrorHandler logError);
void AdjustPamValueDifferences(std::int32_t count, std::int32_t* values,
                               std::int32_t* changedFlags, void* channel,
                               const unsigned char* keys, std::uint32_t mode,
                               ScalarLogErrorHandler logError);

}  // namespace catb::aac::recovered

#endif
