#ifndef CATB_AAC_RECOVERED_PAM_ROW_PREPARATION_H
#define CATB_AAC_RECOVERED_PAM_ROW_PREPARATION_H

#include <cstdint>

namespace catb::aac::recovered {

void BuildPamOrdinaryKeys(const void* state, unsigned char* keys,
                          std::int32_t* keyCount) noexcept;
void PartitionPamRows(const void* state, const std::int32_t* source,
                      std::int32_t* flaggedOutput,
                      std::int32_t* ordinaryOutput) noexcept;
void MergeAndPadPamRows(const void* state, const std::int32_t* flaggedInput,
                        const std::int32_t* ordinaryInput,
                        std::int32_t* output) noexcept;

}  // namespace catb::aac::recovered

#endif
