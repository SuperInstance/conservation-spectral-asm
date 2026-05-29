; laplacian_kernel.asm — Build Laplacian from transition/adjacency matrix
; void build_laplacian(double *trans, double *laplacian, int n)
;   rdi = trans (row-major n×n), rsi = laplacian (row-major n×n), rdx = n

section .data
align 32
.sign_mask:
    times 4 dq 0x8000000000000000

section .text
global build_laplacian
align 32

build_laplacian:
    push    rbx
    push    r12
    push    r13
    push    r14
    push    r15

    mov     r12, rdx            ; r12 = n
    mov     r13, rdi            ; r13 = trans
    mov     r14, rsi            ; r14 = laplacian

    ; Total bytes = n*n*8
    mov     rax, r12
    imul    rax, r12
    shl     rax, 3

    ; Zero out laplacian
    vxorpd  ymm0, ymm0, ymm0
    mov     r15, r14
    mov     rcx, rax
    shr     rcx, 5
    jz      .zero_tail
.zero_loop:
    vmovapd [r15], ymm0
    add     r15, 32
    dec     rcx
    jnz     .zero_loop
.zero_tail:
    mov     rcx, rax
    and     rcx, 31
    jz      .zero_done
.zero_remain:
    mov     byte [r15], 0
    inc     r15
    dec     rcx
    jnz     .zero_remain
.zero_done:

    ; For each row i: compute degree, then copy -trans to L, set diagonal = degree
    xor     r15d, r15d          ; row index

.row_loop:
    mov     rax, r15
    imul    rax, r12
    shl     rax, 3
    lea     rbx, [r13 + rax]    ; rbx = &trans[i][0]

    ; Sum row to get degree
    vxorpd  xmm0, xmm0, xmm0   ; degree accumulator (use scalar + low xmm only)
    mov     rcx, r12
    mov     r11, rbx

.sum_loop_4:
    cmp     rcx, 4
    jl      .sum_tail
    vmovupd ymm1, [r11]
    ; Reduce ymm1 to scalar: extract high, add, then pairwise
    vextractf128 xmm2, ymm1, 1
    addpd   xmm1, xmm2          ; sum pairs
    vunpckhpd xmm2, xmm1, xmm1
    addpd   xmm1, xmm2          ; sum both doubles
    ; xmm1 low = sum of 4 doubles
    addsd   xmm0, xmm1
    add     r11, 32
    sub     rcx, 4
    jmp     .sum_loop_4

.sum_tail:
    test    rcx, rcx
    jz      .sum_done
.sum_scalar:
    addsd   xmm0, [r11]
    add     r11, 8
    dec     rcx
    jnz     .sum_scalar

.sum_done:
    ; xmm0 = degree[i]
    ; Copy -trans row to laplacian row
    mov     rax, r15
    imul    rax, r12
    shl     rax, 3
    lea     r8, [r13 + rax]
    lea     r9, [r14 + rax]
    mov     rcx, r12

.neg_loop_4:
    cmp     rcx, 4
    jl      .neg_tail
    vmovupd ymm1, [r8]
    vxorpd  ymm1, ymm1, [rel .sign_mask]
    vmovupd [r9], ymm1
    add     r8, 32
    add     r9, 32
    sub     rcx, 4
    jmp     .neg_loop_4

.neg_tail:
    test    rcx, rcx
    jz      .neg_done
.neg_scalar:
    movsd   xmm1, [r8]
    xorpd   xmm1, [rel .sign_mask]
    movsd   [r9], xmm1
    add     r8, 8
    add     r9, 8
    dec     rcx
    jnz     .neg_scalar

.neg_done:
    ; Fix diagonal: L[i][i] = degree
    mov     rax, r15
    imul    rax, r12
    add     rax, r15
    shl     rax, 3
    movsd   [r14 + rax], xmm0

    inc     r15
    cmp     r15, r12
    jl      .row_loop

    vzeroupper
    pop     r15
    pop     r14
    pop     r13
    pop     r12
    pop     rbx
    ret
