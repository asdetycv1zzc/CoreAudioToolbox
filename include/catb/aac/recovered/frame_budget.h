#ifndef CATB_AAC_RECOVERED_FRAME_BUDGET_H
#define CATB_AAC_RECOVERED_FRAME_BUDGET_H

namespace catb::aac::recovered {

// Original 0x1803F57C0. state provides fourteen DWORDs; output provides five.
// Native layouts are accessed by copying representations into typed integers.
// The byte write at output+4 precedes a second division using fresh state reads.
// Divisor validity remains the caller's responsibility.
int UpdateScaledDivisionStateAndOutput(void* state, void* output);

// Original 0x180406180. Selectors 0/1/3 use primaryTable; selector 2 uses
// secondaryTable. A selected table has at least eight floats. Invalid selectors
// perform the float ratio division and write neither output. The second segment
// is read only after firstOutput is written, preserving table/output overlap.
void RemapRatioThroughSegmentTable(
    int numerator,
    int denominator,
    const float* primaryTable,
    const float* secondaryTable,
    int tableSelector,
    float* firstOutput,
    float* secondOutput);

}  // namespace catb::aac::recovered

#endif
