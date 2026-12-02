#ifndef CATB_AAC_RECOVERED_TABLE_KERNELS_H
#define CATB_AAC_RECOVERED_TABLE_KERNELS_H

#include <cstdint>

namespace catb::aac::recovered {

// Caller-supplied read-only tables for AccumulatePairTableSums.
// For every processed pair, table8, table13, and table17 must respectively
// contain indices aMagnitude * 8 + bMagnitude, aMagnitude * 13 + bMagnitude,
// and aMagnitude * 17 + bMagnitude, where both magnitudes are computed by
// the function. Each such index must designate an element of its pointed-to
// array. No table extent is inferred from the recovered code.
struct AccumulatePairTableSumsTableBindings {
    const int* table8;   // Original address: 0x18063D070
    const int* table13;  // Original address: 0x18063D170
    const int* table17;  // Original address: 0x18063D420
};

// Caller-supplied read-only tables for accumulateCoefficientCostStatistics.
// For every processed quad, quadCostTable must contain indices
// 16 * firstPairIndex + secondPairIndex; pairCostTable must contain
// firstPairIndex and secondPairIndex. The two low-bit tables must contain
// rows and columns 0..1. No table extent is inferred from the recovered code.
struct CoefficientCostStatisticsTableBindings {
    const unsigned int* quadCostTable;                 // Original address: 0x18063C930
    const unsigned int* pairCostTable;                 // Original address: 0x18063CC30
    const unsigned int (*pairLowBitCostTable)[2];      // Original address: 0x18063CC60
    const unsigned int (*pairLowBitExtraCostTable)[2]; // Original address: 0x18063CC70
};

// These are the six read-only values loaded from fixed data addresses by the
// recovered function. The caller must bind the original values explicitly.
struct ScaledCodebookLengthTableValues {
    std::uint32_t packedLengths1And2;   // Original address: 0x18063CD20
    std::uint32_t packedLengths3And4;   // Original address: 0x18063CDD0
    std::uint32_t packedLengths5And6;   // Original address: 0x18063CFC0
    std::uint32_t packedLengths7And8;   // Original address: 0x18063D070
    std::uint32_t packedLengths9And10;  // Original address: 0x18063D170
    std::uint32_t cost11;               // Original address: 0x18063D420
};

// Caller-supplied read-only tables for accumulateQuadStatistics.
// For every processed group, pairTable9 must contain the signed indices
// 9 * first + second and 9 * third + fourth. radix3Table must contain
// ((firstMagnitude * 3 + secondMagnitude) * 3 + thirdMagnitude) * 3 +
// fourthMagnitude. pairTable8/13/17 must contain the indices
// firstMagnitude * 8/13/17 + secondMagnitude and
// thirdMagnitude * 8/13/17 + fourthMagnitude respectively. Each computed
// index must designate an element of the array object addressed by its pointer;
// no table extents or value limits are inferred from the recovered code.
struct QuadStatisticsTableBindings {
    const std::uint32_t* pairTable9;  // Original address: 0x18063CFC0
    const std::uint32_t* radix3Table; // Original address: 0x18063CDD0
    const std::uint32_t* pairTable8;  // Original address: 0x18063D070
    const std::uint32_t* pairTable13; // Original address: 0x18063D170
    const std::uint32_t* pairTable17; // Original address: 0x18063D420
};

// All table-binding arguments are const and all table pointers designate
// read-only storage. Callers must keep the bound data unchanged and alive for
// the duration of each call, and ensure every computed table index is valid.
// Pointers must preserve the original lookup bias: signed negative indices
// must still designate valid elements in the containing array.
void AccumulatePairTableSums(
    const int* values,
    int valueCount,
    int* out,
    const AccumulatePairTableSumsTableBindings& tables);

void accumulateCoefficientCostStatistics(
    const int* coefficients,
    int coefficientCount,
    unsigned int* statistics,
    const CoefficientCostStatisticsTableBindings& tables);

void FillScaledCodebookLengths(
    void* unused,
    std::int32_t coefficientCount,
    std::int32_t* scaledLengths,
    const ScaledCodebookLengthTableValues& tableValues);

void accumulateQuadStatistics(
    const int* values,
    int count,
    std::uint32_t* statistics,
    const QuadStatisticsTableBindings& tables);

}  // namespace catb::aac::recovered

#endif
