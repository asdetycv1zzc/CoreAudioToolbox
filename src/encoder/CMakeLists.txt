target_sources(catb_aac_recovered PRIVATE
    aac_encoder.cpp
    aac_input_filter.cpp
    aac_lpcm_resampler.cpp
    native_bats_resampler.cpp
    aac_lpcm_frame_encoder.cpp
    aac_lpcm_packet_pump.cpp
    aac_lc_audio_specific_config.cpp
    aac_native_end_state.cpp
    aac_encoder_state.cpp
    aac_encoder_configuration.cpp
    aac_rate_control.cpp
    aac_frame_processing.cpp
    encoder_flow.cpp
)

add_subdirectory(tns)
