; power_iteration.asm — Vectorized power iteration for dominant eigenvalue
; double power_iteration(double *laplacian, double *vector, int n, int max_iter)
;   rdi = laplacian (row-major n×n), rsi = vector (length n, in/out), 
;   rdx = n, rcx = max_iter
; Returns: eigenvalue (Rayleigh quotient) in xmm0

section .text
global power_iteration
align 32

power_iteration:
    push    rbx
    push    r12
    push    r13
    push    r14
    push    r15
    push    rbp
    mov     rbp, rsp
    and     rsp, -32            ; align stack

    mov     r12, rdi            ; laplacian
    mov     r13, rsi            ; vector
    mov     r14, rdx            ; n
    mov     r15, rcx            ; max_iter

    ; Allocate temp y[n] on stack, 32-byte aligned
    mov     rax, r14
    shl     rax, 3
    add     rax, 31
    and     rax, ~31
    sub     rsp, rax
    mov     rbx, rsp            ; rbx = y buffer

    ; Normalize initial vector
    call    .normalize_vec

    xor     r8d, r8d            ; iteration counter

.iter_loop:
    ; y = L * v
    xor     r9d, r9d            ; row index

.mvm_row:
    mov     rax, r9
    imul    rax, r14
    shl     rax, 3
    lea     r10, [r12 + rax]

    vxorpd  xmm0, xmm0, xmm0
    xor     ecx, ecx
    mov     r11, r10
    mov     rax, r13

.mvm_col4:
    mov     rdx, r14
    sub     rdx, rcx
    cmp     rdx, 4
    jl      .mvm_cols

    vmovupd ymm1, [r11]
    vmovupd ymm2, [rax]
    vmulpd  ymm1, ymm1, ymm2
    ; Reduce ymm1 to scalar sum
    vextractf128 xmm2, ymm1, 1
    addpd   xmm1, xmm2
    vunpckhpd xmm2, xmm1, xmm1
    addpd   xmm1, xmm2
    addsd   xmm0, xmm1

    add     r11, 32
    add     rax, 32
    add     ecx, 4
    jmp     .mvm_col4

.mvm_cols:
    test    rdx, rdx
    jz      .mvm_row_done
.mvm_s:
    movsd   xmm1, [r11]
    mulsd   xmm1, [rax]
    addsd   xmm0, xmm1
    add     r11, 8
    add     rax, 8
    dec     rdx
    jnz     .mvm_s

.mvm_row_done:
    movsd   [rbx + r9*8], xmm0

    inc     r9
    cmp     r9, r14
    jl      .mvm_row

    ; Compute lambda = v^T * y (Rayleigh quotient)
    vxorpd  xmm3, xmm3, xmm3
    xor     ecx, ecx
    mov     rax, r13
    lea     rdx, [rbx]

.dot4:
    mov     r9, r14
    sub     r9, rcx
    cmp     r9, 4
    jl      .dots

    vmovupd ymm0, [rax]
    vmovupd ymm1, [rdx]
    vmulpd  ymm0, ymm0, ymm1
    vextractf128 xmm1, ymm0, 1
    addpd   xmm0, xmm1
    vunpckhpd xmm1, xmm0, xmm0
    addpd   xmm0, xmm1
    addsd   xmm3, xmm0

    add     rax, 32
    add     rdx, 32
    add     ecx, 4
    jmp     .dot4

.dots:
    test    r9, r9
    jz      .dot_done
.dot_s:
    movsd   xmm0, [rax]
    mulsd   xmm0, [rdx]
    addsd   xmm3, xmm0
    add     rax, 8
    add     rdx, 8
    dec     r9
    jnz     .dot_s

.dot_done:
    movsd   xmm4, xmm3         ; save lambda

    ; Copy y -> v
    push    rcx
    mov     rcx, r14
.copy_loop:
    movsd   xmm0, [rbx + (rcx-1)*8]
    movsd   [r13 + (rcx-1)*8], xmm0
    dec     ecx
    jnz     .copy_loop
    pop     rcx

    ; Normalize v
    call    .normalize_vec

    inc     r8
    cmp     r8, r15
    jl      .iter_loop

    vmovapd xmm0, xmm4

    mov     rsp, rbp
    vzeroupper
    pop     rbp
    pop     r15
    pop     r14
    pop     r13
    pop     r12
    pop     rbx
    ret

; --- Internal: normalize vector at r13, length r14 ---
.normalize_vec:
    push    rcx
    push    rax
    push    rdx

    vxorpd  xmm0, xmm0, xmm0   ; ||v||^2
    xor     ecx, ecx
    mov     rax, r13

.nv4:
    mov     rdx, r14
    sub     rdx, rcx
    cmp     rdx, 4
    jl      .nvs

    vmovupd ymm1, [rax]
    vmulpd  ymm1, ymm1, ymm1
    vextractf128 xmm2, ymm1, 1
    addpd   xmm1, xmm2
    vunpckhpd xmm2, xmm1, xmm1
    addpd   xmm1, xmm2
    addsd   xmm0, xmm1

    add     rax, 32
    add     ecx, 4
    jmp     .nv4

.nvs:
    test    rdx, rdx
    jz      .nv_done_sq
.nv_s:
    movsd   xmm1, [rax]
    mulsd   xmm1, xmm1
    addsd   xmm0, xmm1
    add     rax, 8
    dec     rdx
    jnz     .nv_s

.nv_done_sq:
    sqrtsd  xmm0, xmm0
    xorpd   xmm1, xmm1
    ucomisd xmm0, xmm1
    jbe     .nv_ret             ; skip if <= 0

    ; Divide each element by ||v||
    mov     rax, r13
    xor     ecx, ecx

.div4:
    mov     rdx, r14
    sub     rdx, rcx
    cmp     rdx, 4
    jl      .divs

    vmovupd xmm2, [rax]         ; use xmm to avoid broadcast issues
    movsd   xmm3, [rax+8]
    movsd   xmm4, [rax+16]
    movsd   xmm5, [rax+24]
    divsd   xmm2, xmm0
    divsd   xmm3, xmm0
    divsd   xmm4, xmm0
    divsd   xmm5, xmm0
    movsd   [rax], xmm2
    movsd   [rax+8], xmm3
    movsd   [rax+16], xmm4
    movsd   [rax+24], xmm5

    add     rax, 32
    add     ecx, 4
    jmp     .div4

.divs:
    test    rdx, rdx
    jz      .nv_ret
.div_s:
    movsd   xmm1, [rax]
    divsd   xmm1, xmm0
    movsd   [rax], xmm1
    add     rax, 8
    dec     rdx
    jnz     .div_s

.nv_ret:
    pop     rdx
    pop     rax
    pop     rcx
    ret
