#ifndef CATB_AAC_RECOVERED_NATIVE_TABLES_H
#define CATB_AAC_RECOVERED_NATIVE_TABLES_H

#include "encoder_flow.h"
#include "frame_budget.h"
#include "grouped_values.h"
#include "grouped_spectral.h"
#include "pam_kernels.h"
#include "pam_quantization.h"
#include "psychoacoustic_kernels.h"
#include "sample_arithmetic.h"
#include "signal_scaling.h"
#include "spectral_codes.h"
#include "table_kernels.h"

namespace catb::aac::recovered {

// The immutable capture spans 3956 bytes from 0x18063C930 through the DWORD
// beginning at 0x18063D8A0. Native lookup indices must resolve within this
// captured 989-DWORD array. This does not recover logical table extents or
// behavior outside the captured window.
const AccumulatePairTableSumsTableBindings& NativeAccumulatePairTableSumsTables() noexcept;
const CoefficientCostStatisticsTableBindings& NativeCoefficientCostStatisticsTables() noexcept;
const ScaledCodebookLengthTableValues& NativeScaledCodebookLengthTableValues() noexcept;
const QuadStatisticsTableBindings& NativeQuadStatisticsTables() noexcept;
const PamScaleClassTableBindings& NativePamScaleClassTables() noexcept;

// Spectral bindings expose only the captured windows [0x18063C930, 0x18063D8A4)
// (989 DWORDs) and [0x18063E000, 0x18063F000) (1024 DWORDs, split into 2048
// little-endian unsigned-short code words). The first window is also exposed as
// 989 {unsigned low, signed high} length pairs. These windows do not define
// logical table extents or input domains; callers must ensure every computed
// signed index stays within its corresponding captured array object.
const SpectralCodeTableBindings& NativeSpectralCodeTables() noexcept;

void AccumulatePairTableSums(const int* values, int valueCount, int* out);
void accumulateCoefficientCostStatistics(
    const int* coefficients,
    int coefficientCount,
    unsigned int* statistics);
void FillScaledCodebookLengths(
    void* unused,
    std::int32_t coefficientCount,
    std::int32_t* scaledLengths);
void accumulateQuadStatistics(
    const int* values,
    int count,
    std::uint32_t* statistics);
void ComputePamScaleAndClass(
    int bitRate,
    int lowerClass,
    int upperClass,
    int requestedClass,
    float* scaleOut,
    int* classOut);
void EncodeTupleCodes(
    const int* samples,
    int sampleCount,
    int codebookTag,
    void* bitStream);

// Recovered grouped-record traversal, bound to the same captured spectral tables.
inline void ForEachGroupedRecord(
    void* records, void* groupTable, int* targets, void* bitStream)
{
    ForEachGroupedRecord(records, groupTable, targets, bitStream, NativeSpectralCodeTables());
}

}  // namespace catb::aac::recovered

#endif
