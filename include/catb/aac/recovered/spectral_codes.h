#ifndef CATB_AAC_RECOVERED_SPECTRAL_CODES_H
#define CATB_AAC_RECOVERED_SPECTRAL_CODES_H

namespace catb::aac::recovered {

struct SpectralCodeLengthPair {
    unsigned short low;
    short high;
};

// Every pointer is caller-bound; this API does not supply or infer table data
// or extents. Types match the accesses at the original absolute addresses.
// The signed lookup expressions below are retained. Bind each pointer with
// whatever in-array bias is required for every computed signed index to name a
// valid element. Keep the referenced read-only arrays alive and unchanged for
// the duration of the call. No coefficient range or table length is assumed.
struct SpectralCodeTableBindings {
    const unsigned short* quadCodes;               // 0x18063E400, unsigned short[q]
    const unsigned short* quadCodesAlt;            // 0x18063E4B0, unsigned short[q]
    const unsigned short* quadMagnitudeCodes;      // 0x18063E510, unsigned short[q]
    const unsigned short* quadMagnitudeCodesAlt;   // 0x18063E5C0, unsigned short[q]
    const unsigned short* pairCodes;               // 0x18063E6C0, unsigned short[p]
    const unsigned short* pairCodesAlt;            // 0x18063E770, unsigned short[p]
    const unsigned short* pairMagnitudeCodes;      // 0x18063E7D0, unsigned short[m8]
    const unsigned short* pairMagnitudeCodesAlt;   // 0x18063E850, unsigned short[m8]
    const unsigned short* pairMagnitude13Codes;    // 0x18063E8D0, unsigned short[m13]
    const unsigned short* pairMagnitude13CodesAlt; // 0x18063EA30, unsigned short[m13]
    const unsigned short* escapeCodes;             // 0x18063EB90, unsigned short[e]

    const SpectralCodeLengthPair* quadLengths;          // 0x18063CD20, pair[q].high / pair[q].low
    const SpectralCodeLengthPair* quadMagnitudeLengths; // 0x18063CDD0, pair[q].high / pair[q].low
    const SpectralCodeLengthPair* pairLengths;          // 0x18063CFC0, pair[p].high / pair[p].low
    const SpectralCodeLengthPair* pairMagnitudeLengths; // 0x18063D070, pair[m8].high / pair[m8].low
    const SpectralCodeLengthPair* pairMagnitude13Lengths; // 0x18063D170, pair[m13].high / pair[m13].low
    const int* escapeLengths;                           // 0x18063D420, int[e]
};

// q = (((tuple[0] * 3 + tuple[1]) * 3 + tuple[2]) * 3 + tuple[3]),
// computed with signed long long arithmetic from the original int components.
// p = (long long)tuple[0] * 9 + tuple[1], also signed. Magnitude indexes are
// m8 = (long long)magnitude[0] * 8 + magnitude[1],
// m13 = (long long)magnitude[0] * 13 + magnitude[1], and
// e = (long long)clamped0 * 17 + clamped1; escapeLengths uses the same e.
// Code-word element offsets are 2*q, 2*p, 2*m8, 2*m13, or 2*e bytes;
// length-pair accesses use 4*index + 0 for low and +2 for high, and
// escapeLengths uses 4*e bytes. All offsets use signed long long indexes.
// Each indexed access requires its corresponding element; no finite minimum
// table window can be inferred without input-range and table-extent contracts.
void EncodeTupleCodes(
    const int* samples,
    int sampleCount,
    int codebookTag,
    void* bitStream,
    const SpectralCodeTableBindings& tables);

}  // namespace catb::aac::recovered

#endif
