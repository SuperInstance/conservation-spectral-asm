; conservation_ratio.asm — Compute conservation ratio (Rayleigh quotient)
; double conservation_ratio(double *laplacian, double *attributes, int n)
;   rdi = laplacian (row-major n×n), rsi = attributes (length n), rdx = n
; Returns: v^T L v / v^T v  in xmm0

section .text
global conservation_ratio
align 32

conservation_ratio:
    push    rbx
    push    r12
    push    r13
    push    r14
    push    r15
    push    rbp
    mov     rbp, rsp
    and     rsp, -32

    mov     r12, rdi            ; laplacian
    mov     r13, rsi            ; attributes
    mov     r14, rdx            ; n

    ; Allocate Lv[n] on stack
    mov     rax, r14
    shl     rax, 3
    add     rax, 31
    and     rax, ~31
    sub     rsp, rax
    mov     r15, rsp            ; Lv buffer

    ; Compute Lv = L * attributes
    xor     r8d, r8d

.mvm_row:
    mov     rax, r8
    imul    rax, r14
    shl     rax, 3
    lea     r9, [r12 + rax]

    vxorpd  xmm0, xmm0, xmm0
    xor     ecx, ecx
    mov     r10, r9
    mov     r11, r13

.mvm4:
    mov     rax, r14
    sub     rax, rcx
    cmp     rax, 4
    jl      .mvms

    vmovupd ymm1, [r10]
    vmovupd ymm2, [r11]
    vmulpd  ymm1, ymm1, ymm2
    vextractf128 xmm2, ymm1, 1
    addpd   xmm1, xmm2
    vunpckhpd xmm2, xmm1, xmm1
    addpd   xmm1, xmm2
    addsd   xmm0, xmm1

    add     r10, 32
    add     r11, 32
    add     ecx, 4
    jmp     .mvm4

.mvms:
    test    rax, rax
    jz      .mvm_row_done
.mvm_s:
    movsd   xmm1, [r10]
    mulsd   xmm1, [r11]
    addsd   xmm0, xmm1
    add     r10, 8
    add     r11, 8
    dec     rax
    jnz     .mvm_s

.mvm_row_done:
    movsd   [r15 + r8*8], xmm0
    inc     r8
    cmp     r8, r14
    jl      .mvm_row

    ; Numerator: v^T * Lv
    vxorpd  xmm4, xmm4, xmm4
    xor     ecx, ecx
    mov     rax, r13
    mov     rdx, r15

.num4:
    mov     r8, r14
    sub     r8, rcx
    cmp     r8, 4
    jl      .nums

    vmovupd ymm0, [rax]
    vmovupd ymm1, [rdx]
    vmulpd  ymm0, ymm0, ymm1
    vextractf128 xmm1, ymm0, 1
    addpd   xmm0, xmm1
    vunpckhpd xmm1, xmm0, xmm0
    addpd   xmm0, xmm1
    addsd   xmm4, xmm0

    add     rax, 32
    add     rdx, 32
    add     ecx, 4
    jmp     .num4

.nums:
    test    r8, r8
    jz      .num_done
.num_s:
    movsd   xmm0, [rax]
    mulsd   xmm0, [rdx]
    addsd   xmm4, xmm0
    add     rax, 8
    add     rdx, 8
    dec     r8
    jnz     .num_s

.num_done:
    ; xmm4 = numerator

    ; Denominator: v^T * v
    vxorpd  xmm5, xmm5, xmm5
    xor     ecx, ecx
    mov     rax, r13

.den4:
    mov     r8, r14
    sub     r8, rcx
    cmp     r8, 4
    jl      .dens

    vmovupd ymm0, [rax]
    vmulpd  ymm0, ymm0, ymm0
    vextractf128 xmm1, ymm0, 1
    addpd   xmm0, xmm1
    vunpckhpd xmm1, xmm0, xmm0
    addpd   xmm0, xmm1
    addsd   xmm5, xmm0

    add     rax, 32
    add     ecx, 4
    jmp     .den4

.dens:
    test    r8, r8
    jz      .den_done
.den_s:
    movsd   xmm0, [rax]
    mulsd   xmm0, xmm0
    addsd   xmm5, xmm0
    add     rax, 8
    dec     r8
    jnz     .den_s

.den_done:
    ; xmm5 = denominator
    ; Return numerator / denominator
    xorpd   xmm0, xmm0
    ucomisd xmm5, xmm0
    jbe     .zero_den

    divsd   xmm4, xmm5
    vmovapd xmm0, xmm4

.cleanup:
    mov     rsp, rbp
    vzeroupper
    pop     rbp
    pop     r15
    pop     r14
    pop     r13
    pop     r12
    pop     rbx
    ret

.zero_den:
    vxorpd  xmm0, xmm0, xmm0
    jmp     .cleanup
