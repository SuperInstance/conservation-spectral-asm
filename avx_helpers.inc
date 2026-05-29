; avx_helpers.inc — Common AVX2 helper macros for horizontal sum
;
; HORIZONTAL_SUM_PD xmm_src, xmm_tmp
;   Sums the two doubles in xmm_src, result in low element of xmm_src
;   Clobbers xmm_tmp
;
; For ymm registers, first do vextractf128 + vaddpd to reduce to xmm, then use this.

%macro HORIZONTAL_SUM_PD 2
    vunpckhpd   %2, %1, %1        ; copy high double to low
    vaddsd      %1, %1, %2        ; sum both doubles
%endmacro
