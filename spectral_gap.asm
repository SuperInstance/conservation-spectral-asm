; spectral_gap.asm — Find largest gap between consecutive eigenvalues
; double spectral_gap(double *eigenvalues, int n)
;   rdi = eigenvalues (sorted ascending), rsi = n
; Returns max gap in xmm0

section .text
global spectral_gap
align 32

spectral_gap:
    push    rbx
    push    r12

    mov     r12, rsi            ; n
    mov     rbx, rdi            ; eigenvalues

    cmp     r12, 2
    jl      .too_small

    xorpd   xmm0, xmm0         ; max_gap = 0
    xor     ecx, ecx            ; i = 0

.gap_loop:
    lea     eax, [rcx + 1]
    cmp     rax, r12
    jge     .gap_done

    movsd   xmm1, [rbx + rax*8]     ; eigenvalues[i+1]
    subsd   xmm1, [rbx + rcx*8]     ; gap = ev[i+1] - ev[i]

    ; if xmm1 > xmm0, xmm0 = xmm1
    ucomisd xmm1, xmm0
    jbe     .gap_skip
    movapd  xmm0, xmm1

.gap_skip:
    inc     ecx
    jmp     .gap_loop

.gap_done:
    pop     r12
    pop     rbx
    ret

.too_small:
    xorpd   xmm0, xmm0
    pop     r12
    pop     rbx
    ret
