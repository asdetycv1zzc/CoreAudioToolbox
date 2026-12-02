#ifndef CATB_AAC_RECOVERED_BACKEND_SIX_RUNTIME_H
#define CATB_AAC_RECOVERED_BACKEND_SIX_RUNTIME_H

#include "analysis_initialization.h"
#include "analysis_transform.h"

namespace catb::aac::recovered {

// Native 0012D0 / 0018B0 feature dispatch, independent of PAM's 7F8940.
// The recovered owned numerical domain supports backend 0 and backend 6.
std::int32_t NativeAnalysisBackendSelector() noexcept;
const AnalysisInitializationBindings& NativeMidsizeAnalysisInitializationBindings() noexcept;
void BindNativeMidsizeAnalysisForward(AnalysisNumericalBindings& bindings) noexcept;

}  // namespace catb::aac::recovered
#endif
