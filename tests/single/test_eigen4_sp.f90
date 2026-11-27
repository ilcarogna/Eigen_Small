!==============================================================================
! test_eigen4_sp.f90 -- test del kernel 4x4 (Jacobi) di eigen_small
!
! A differenza di 2x2 e 3x3, il 4x4 e' iterativo: oltre alla correttezza sui
! casi noti serve verificare che la convergenza regga sui casi degeneri e
! quasi degeneri. I casi con spettro noto non usano LAPACK come oracolo:
!   A = Q diag(D) Q^T con Q rotazione casuale 4x4 (6 rotazioni di Givens),
! quindi gli autovalori attesi sono i D (ordinati) e si controllano
!   - errore autovalori   max|lambda - D| / max|D|              [eps]
!   - residuo             max|A U - U Lambda| / max|D|          [eps]
!   - ortonormalita'      max|U^T U - I|                        [eps]
!   - ordine crescente    lambda(1) <= ... <= lambda(4)
! per molte rotazioni casuali (piu' la matrice non ruotata). Il residuo e
! l'ortonormalita' non dipendono dal gap: verificano che gli autovettori
! siano buoni quanto lo permette un metodo backward-stable anche nei cluster.
!
! Sezioni:
!   1) autovalori noti con molteplicita' 1, 2+1+1, 2+2, 3+1, 4, nulli, negativi
!   2) matrici note (identita', nulla, tutti 1, Toeplitz tridiagonale)
!   3) cluster con gap da 1e-1 fino a ~eps (quattro configurazioni)
!   4) invarianza di scala (1e+E e 1e-E)
!   5) uplo 'U','L','F' (anche minuscole): la parte non selezionata NON viene
!      letta (riempita di valori enormi), e eig_inplace == eig_safe
!   6) statistico: matrici casuali (SPD e indefinite) contro LAPACK
!
! Esce con codice di errore diverso da zero se un controllo fallisce.
!
! Compilazione (da Makefile): make bin/test_eigen4_sp
!==============================================================================
program test_eigen4_sp
  use iso_fortran_env, only: wp => real32, i8 => int64, output_unit
  use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
  use eigen_small
  implicit none

  interface
    subroutine ssyev(jobz, uplo, n, a, lda, w, work, lwork, info)
      import wp
      character, intent(in)    :: jobz, uplo
      integer,   intent(in)    :: n, lda, lwork
      real(wp),  intent(inout) :: a(lda, *)
      real(wp),  intent(out)   :: w(*)
      real(wp),  intent(out)   :: work(*)
      integer,   intent(out)   :: info
    end subroutine ssyev
  end interface

  real(wp), parameter :: EPS = epsilon(1.0_wp)
  ! Soglie in unita' di eps (pochi eps per un metodo backward-stable 4x4)
  real(wp), parameter :: TOL_LAM = 30.0_wp, TOL_RES = 30.0_wp, TOL_ORT = 30.0_wp
  integer,  parameter :: NROT  = 500         ! rotazioni casuali per caso
  integer,  parameter :: N_RND = 500000      ! matrici del test statistico
  integer,  parameter :: GAPK  = int(-log10(EPS)) - 2   ! gap minimo 10^-GAPK
  integer,  parameter :: EXPSC = min(20, int(0.5_wp*range(1.0_wp)))   ! scala 10^+-EXPSC

  integer(i8) :: state = 20260101_i8
  integer :: n_ok = 0, n_fail = 0

  write(output_unit,'(/,a)') repeat('=',78)
  write(output_unit,'(a,es9.2,a)') '  TEST eigen_small 4x4 (Jacobi): eps = ', EPS, '  (errori in unita'' di eps)'
  write(output_unit,'(a,/)') repeat('=',78)

  call sez_autovalori_noti()
  call sez_matrici_note()
  call sez_cluster()
  call sez_scala()
  call sez_uplo()
  call sez_statistico()

  write(output_unit,'(/,a)') repeat('=',78)
  write(output_unit,'(a,i0,a,i0,a)') '  TOTALE: ', n_ok, ' OK,  ', n_fail, ' FAIL'
  write(output_unit,'(a,/)') repeat('=',78)
  if (n_fail > 0) error stop 1

contains

  !=============================================================================
  ! Utilita'
  !=============================================================================

  !> LCG deterministico a 64 bit, reale in [0,1)
  function rnd() result(x)
    real(wp) :: x
    state = mod(state * 1103515245_i8 + 12345_i8, 2147483648_i8)
    x = real(state, wp) / 2147483648.0_wp
  end function rnd

  function eye() result(I4)
    real(wp) :: I4(4,4)
    integer :: i
    I4 = 0.0_wp
    do i = 1, 4
      I4(i,i) = 1.0_wp
    end do
  end function eye

  !> Rotazione casuale 4x4: prodotto di 6 rotazioni di Givens
  function rot4() result(Q)
    real(wp) :: Q(4,4), G(4,4), t
    integer :: p, q2
    Q = eye()
    do p = 1, 3
      do q2 = p+1, 4
        t = 6.283185307179586_wp * rnd()
        G = eye()
        G(p,p) = cos(t);  G(q2,q2) = cos(t)
        G(p,q2) = -sin(t);  G(q2,p) = sin(t)
        Q = matmul(Q, G)
      end do
    end do
  end function rot4

  !> A = Q diag(D) Q^T, resa esattamente simmetrica
  function costruisci(Q, D) result(A)
    real(wp), intent(in) :: Q(4,4), D(4)
    real(wp) :: A(4,4)
    A = matmul(Q * spread(D, 1, 4), transpose(Q))
    A = 0.5_wp * (A + transpose(A))
  end function costruisci

  !> Vettore crescente (inserzione)
  function ordinato(D) result(S)
    real(wp), intent(in) :: D(4)
    real(wp) :: S(4), x
    integer :: i, j
    S = D
    do i = 2, 4
      x = S(i);  j = i - 1
      do while (j >= 1)
        if (S(j) <= x) exit
        S(j+1) = S(j);  j = j - 1
      end do
      S(j+1) = x
    end do
  end function ordinato

  !> Errori [eps] di eig_safe(A) rispetto agli autovalori attesi Ds (crescenti)
  subroutine errori(A, Ds, e_lam, e_res, e_ort, ordine_ok)
    real(wp), intent(in)  :: A(4,4), Ds(4)
    real(wp), intent(out) :: e_lam, e_res, e_ort
    logical,  intent(out) :: ordine_ok
    real(wp) :: lam(4), U(4,4), nrm
    nrm = maxval(abs(Ds))
    if (nrm <= 0.0_wp) nrm = 1.0_wp      ! matrice nulla: errori assoluti
    call eig_safe(A, lam, U)
    e_lam = maxval(abs(lam - Ds)) / nrm / EPS
    e_res = maxval(abs(matmul(A, U) - U * spread(lam, 1, 4))) / nrm / EPS
    e_ort = maxval(abs(matmul(transpose(U), U) - eye())) / EPS
    ordine_ok = all(lam(2:4) >= lam(1:3))
  end subroutine errori

  !> Registra un risultato: ok se tutti gli errori sono sotto soglia e finiti
  subroutine registra(label, e_lam, e_res, e_ort, ordine_ok)
    character(len=*), intent(in) :: label
    real(wp), intent(in) :: e_lam, e_res, e_ort
    logical,  intent(in) :: ordine_ok
    logical :: ok
    ok = (e_lam <= TOL_LAM) .and. (e_res <= TOL_RES) .and. (e_ort <= TOL_ORT) .and. ordine_ok
    if (ok) then
      n_ok = n_ok + 1
      write(output_unit,'(4x,a,a28,3f8.2)') 'OK   ', label, e_lam, e_res, e_ort
    else
      n_fail = n_fail + 1
      write(output_unit,'(4x,a,a28,3es10.2,l3)') 'FAIL ', label, e_lam, e_res, e_ort, ordine_ok
    end if
  end subroutine registra

  subroutine intestazione(titolo, colonne)
    character(len=*), intent(in) :: titolo
    logical, intent(in), optional :: colonne
    write(output_unit,'(/,a)') '  '//titolo
    if (present(colonne)) then
      if (.not. colonne) return
    end if
    write(output_unit,'(4x,a,a28,3a8)') '     ', 'caso (peggiore su rotazioni)', 'lambda', 'residuo', 'U^TU-I'
  end subroutine intestazione

  !> Peggiore errore su matrice non ruotata + NROT rotazioni casuali di D
  subroutine caso_D(label, D)
    character(len=*), intent(in) :: label
    real(wp), intent(in) :: D(4)
    real(wp) :: Ds(4), A(4,4), el, er, eo, wl, wr, wo
    logical :: ok, ok_tot
    integer :: k
    Ds = ordinato(D)
    wl = 0;  wr = 0;  wo = 0;  ok_tot = .true.
    do k = 0, NROT
      if (k == 0) then
        A = 0.0_wp
        A(1,1) = D(1);  A(2,2) = D(2);  A(3,3) = D(3);  A(4,4) = D(4)
      else
        A = costruisci(rot4(), D)
      end if
      call errori(A, Ds, el, er, eo, ok)
      ! maxv propaga i NaN (max intrinseco no)
      wl = maxv(wl, el);  wr = maxv(wr, er);  wo = maxv(wo, eo)
      ok_tot = ok_tot .and. ok
    end do
    call registra(label, wl, wr, wo, ok_tot)
  end subroutine caso_D

  !=============================================================================
  ! 1) Autovalori noti
  !=============================================================================
  subroutine sez_autovalori_noti()
    call intestazione('1) Spettri noti (matrice non ruotata + rotazioni casuali)')
    call caso_D('distinti [1,2,3,4]',        [1.0_wp, 2.0_wp, 3.0_wp, 4.0_wp])
    call caso_D('diagonale [3,1,4,2]',       [3.0_wp, 1.0_wp, 4.0_wp, 2.0_wp])
    call caso_D('2+1+1 [1,2,2,7]',           [1.0_wp, 2.0_wp, 2.0_wp, 7.0_wp])
    call caso_D('2+2 [1,1,2,2]',             [1.0_wp, 1.0_wp, 2.0_wp, 2.0_wp])
    call caso_D('3+1 [1,1,1,5]',             [1.0_wp, 1.0_wp, 1.0_wp, 5.0_wp])
    call caso_D('3+1 [-4,2,2,2]',            [-4.0_wp, 2.0_wp, 2.0_wp, 2.0_wp])
    call caso_D('4 uguali [3,3,3,3]',        [3.0_wp, 3.0_wp, 3.0_wp, 3.0_wp])
    call caso_D('4 uguali negativi',         [-2.0_wp, -2.0_wp, -2.0_wp, -2.0_wp])
    call caso_D('nulli multipli [0,0,0,4]',  [0.0_wp, 0.0_wp, 0.0_wp, 4.0_wp])
    call caso_D('singolare [0,1,2,3]',       [0.0_wp, 1.0_wp, 2.0_wp, 3.0_wp])
    call caso_D('indefinita [-3,-1,2,5]',    [-3.0_wp, -1.0_wp, 2.0_wp, 5.0_wp])
    call caso_D('negativa [-9,-4,-2,-1]',    [-9.0_wp, -4.0_wp, -2.0_wp, -1.0_wp])
    call caso_D('+- [-1,-1,1,1]',            [-1.0_wp, -1.0_wp, 1.0_wp, 1.0_wp])
    call caso_D('grading [1e-6,1e-3,1,1e3]', [1.0e-6_wp, 1.0e-3_wp, 1.0_wp, 1.0e3_wp])
  end subroutine sez_autovalori_noti

  !=============================================================================
  ! 2) Matrici note
  !=============================================================================
  subroutine sez_matrici_note()
    real(wp) :: A(4,4), Z(4,4), D(4), el, er, eo
    logical :: ok
    integer :: i, k
    real(wp), parameter :: PI = 3.141592653589793_wp

    call intestazione('2) Matrici note')

    call errori(eye(), [1.0_wp, 1.0_wp, 1.0_wp, 1.0_wp], el, er, eo, ok)
    call registra('identita''', el, er, eo, ok)

    Z = 0.0_wp
    call errori(Z, [0.0_wp, 0.0_wp, 0.0_wp, 0.0_wp], el, er, eo, ok)
    call registra('matrice nulla', el, er, eo, ok)

    A = 1.0_wp
    call errori(A, [0.0_wp, 0.0_wp, 0.0_wp, 4.0_wp], el, er, eo, ok)
    call registra('tutti 1 (rango 1)', el, er, eo, ok)

    ! Toeplitz tridiagonale [-1, 2, -1]: lambda_k = 2 - 2 cos(k pi / 5)
    A = 0.0_wp
    do i = 1, 4
      A(i,i) = 2.0_wp
    end do
    do i = 1, 3
      A(i,i+1) = -1.0_wp;  A(i+1,i) = -1.0_wp
    end do
    do k = 1, 4
      D(k) = 2.0_wp - 2.0_wp*cos(real(k, wp)*PI/5.0_wp)
    end do
    call errori(A, D, el, er, eo, ok)
    call registra('Toeplitz [-1,2,-1]', el, er, eo, ok)

    ! Due blocchi 2x2 disaccoppiati: [[2,1],[1,2]] (1,3) e [[5,2],[2,5]] (3,7)
    A = 0.0_wp
    A(1:2,1:2) = reshape([2.0_wp, 1.0_wp, 1.0_wp, 2.0_wp], [2,2])
    A(3:4,3:4) = reshape([5.0_wp, 2.0_wp, 2.0_wp, 5.0_wp], [2,2])
    call errori(A, [1.0_wp, 3.0_wp, 3.0_wp, 7.0_wp], el, er, eo, ok)
    call registra('blocchi 2x2+2x2', el, er, eo, ok)

    ! Scalare per una matrice (aI): ogni base ortonormale e' valida
    A = -5.0_wp*eye()
    call errori(A, [-5.0_wp, -5.0_wp, -5.0_wp, -5.0_wp], el, er, eo, ok)
    call registra('-5*I', el, er, eo, ok)
  end subroutine sez_matrici_note

  !=============================================================================
  ! 3) Cluster: gap relativo g = 10^-k, k = 1..GAPK
  !=============================================================================
  subroutine sez_cluster()
    real(wp) :: g, wl(4), wr(4), wo(4), el, er, eo, A(4,4), D(4)
    logical :: ok_tot(4), ok
    integer :: k, c, r
    character(len=28), parameter :: nome(4) = [character(len=28) :: &
      '1 cluster  [1,1+g,2,3]', '2 cluster  [1,1+g,3,3+g]', &
      '3 cluster  [1,1+g,1+2g,4]', '4 cluster  [1,1+g,1+2g,1+3g]']

    call intestazione('3) Cluster, gap g = 1e-1 .. 1e-'//trim(i2s(GAPK))//' (peggiore su g e rotazioni)')
    wl = 0;  wr = 0;  wo = 0;  ok_tot = .true.
    do k = 1, GAPK
      g = 10.0_wp**(-k)
      do c = 1, 4
        select case (c)
        case (1);  D = [1.0_wp, 1.0_wp+g, 2.0_wp, 3.0_wp]
        case (2);  D = [1.0_wp, 1.0_wp+g, 3.0_wp, 3.0_wp+g]
        case (3);  D = [1.0_wp, 1.0_wp+g, 1.0_wp+2.0_wp*g, 4.0_wp]
        case (4);  D = [1.0_wp, 1.0_wp+g, 1.0_wp+2.0_wp*g, 1.0_wp+3.0_wp*g]
        end select
        do r = 1, NROT/5
          A = costruisci(rot4(), D)
          call errori(A, ordinato(D), el, er, eo, ok)
          wl(c) = maxv(wl(c), el);  wr(c) = maxv(wr(c), er);  wo(c) = maxv(wo(c), eo)
          ok_tot(c) = ok_tot(c) .and. ok
        end do
      end do
    end do
    do c = 1, 4
      call registra(nome(c), wl(c), wr(c), wo(c), ok_tot(c))
    end do
  end subroutine sez_cluster

  !=============================================================================
  ! 4) Scala: A -> 10^(+-E) A non cambia gli autovettori ne' l'accuratezza
  !=============================================================================
  subroutine sez_scala()
    call intestazione('4) Invarianza di scala 10^(+-'//trim(i2s(EXPSC))//')')
    call caso_D('x 1e+E [1,2,3,4]',  10.0_wp**EXPSC * [1.0_wp, 2.0_wp, 3.0_wp, 4.0_wp])
    call caso_D('x 1e-E [1,2,3,4]',  10.0_wp**(-EXPSC) * [1.0_wp, 2.0_wp, 3.0_wp, 4.0_wp])
    call caso_D('x 1e+E 2+2',        10.0_wp**EXPSC * [-1.0_wp, -1.0_wp, 2.0_wp, 2.0_wp])
    call caso_D('x 1e-E 2+2',        10.0_wp**(-EXPSC) * [-1.0_wp, -1.0_wp, 2.0_wp, 2.0_wp])
    call caso_D('x 1e+E [0,0,0,4]',  10.0_wp**EXPSC * [0.0_wp, 0.0_wp, 0.0_wp, 4.0_wp])
    call caso_D('x 1e-E [0,0,0,4]',  10.0_wp**(-EXPSC) * [0.0_wp, 0.0_wp, 0.0_wp, 4.0_wp])
  end subroutine sez_scala

  !=============================================================================
  ! 5) uplo e coerenza tra le interfacce
  !=============================================================================
  subroutine sez_uplo()
    real(wp), parameter :: GARBAGE = 1.0e30_wp
    real(wp) :: A(4,4), B(4,4), M(4,4), lamF(4), UF(4,4), lam(4), U(4,4)
    integer :: k, i, j, nbad_u, nbad_l, nbad_ip
    character(len=1), parameter :: cu(2) = ['U', 'u'], cl(2) = ['L', 'l']

    call intestazione('5) uplo e interfacce (confronto esatto, parte non letta = 1e30)', .false.)
    nbad_u = 0;  nbad_l = 0;  nbad_ip = 0
    do k = 1, 2000
      do j = 1, 4
        do i = j, 4
          A(i,j) = 2.0_wp*rnd() - 1.0_wp;  A(j,i) = A(i,j)
        end do
      end do
      call eig_safe(A, lamF, UF)               ! riferimento: 'F'

      do i = 1, 2
        B = A                                   ! 'U': triangolo inferiore = spazzatura
        do j = 1, 3
          B(j+1:4, j) = GARBAGE
        end do
        call eig_safe(B, lam, U, cu(i))
        if (diversi_1(lam, lamF) .or. diversi_2(U, UF)) nbad_u = nbad_u + 1

        B = A                                   ! 'L': triangolo superiore = spazzatura
        do j = 2, 4
          B(1:j-1, j) = GARBAGE
        end do
        call eig_safe(B, lam, U, cl(i))
        if (diversi_1(lam, lamF) .or. diversi_2(U, UF)) nbad_l = nbad_l + 1
      end do

      M = A                                     ! eig_inplace == eig_safe
      call eig_inplace(M, lam)
      if (diversi_1(lam, lamF) .or. diversi_2(M, UF)) nbad_ip = nbad_ip + 1
    end do
    call registra_esatto('uplo = U/u (inferiore non letto)', nbad_u)
    call registra_esatto('uplo = L/l (superiore non letto)', nbad_l)
    call registra_esatto('eig_inplace == eig_safe', nbad_ip)
  end subroutine sez_uplo

  subroutine registra_esatto(label, nbad)
    character(len=*), intent(in) :: label
    integer, intent(in) :: nbad
    if (nbad == 0) then
      n_ok = n_ok + 1
      write(output_unit,'(4x,a,a)') 'OK   ', label
    else
      n_fail = n_fail + 1
      write(output_unit,'(4x,a,a,a,i0,a)') 'FAIL ', label, ': ', nbad, ' casi diversi'
    end if
  end subroutine registra_esatto

  !=============================================================================
  ! 6) Statistico: matrici casuali contro LAPACK
  !=============================================================================
  subroutine sez_statistico()
    real(wp) :: A(4,4), W(4,4), lam(4), U(4,4), lr(4), Lm(4,4), work(256), nrm
    real(wp) :: wl(2), wr(2), wo(2), wv(2)
    integer :: k, f, i, j, info
    character(len=28), parameter :: nome(2) = [character(len=28) :: &
      'SPD casuali vs ssyev', 'simmetriche vs ssyev']
    logical :: ok(2)

    call intestazione('6) '//trim(i2s(N_RND))//' matrici casuali per famiglia, confronto con LAPACK')
    ok = .true.
    wl = 0;  wr = 0;  wo = 0;  wv = 0
    do f = 1, 2
      do k = 1, N_RND
        if (f == 1) then
          Lm = 0.0_wp
          do j = 1, 4
            do i = j, 4
              Lm(i,j) = rnd()
            end do
          end do
          A = matmul(Lm, transpose(Lm))
        else
          do j = 1, 4
            do i = j, 4
              A(i,j) = 2.0_wp*rnd() - 1.0_wp;  A(j,i) = A(i,j)
            end do
          end do
        end if
        call eig_safe(A, lam, U)
        W = A
        call ssyev('V', 'U', 4, W, 4, lr, work, 256, info)
        nrm = max(maxval(abs(lr)), tiny(1.0_wp))
        wl(f) = maxv(wl(f), maxval(abs(lam - lr)) / nrm / EPS)
        wr(f) = maxv(wr(f), maxval(abs(matmul(A, U) - U * spread(lam, 1, 4))) / nrm / EPS)
        wo(f) = maxv(wo(f), maxval(abs(matmul(transpose(U), U) - eye())) / EPS)
        wv(f) = maxv(wv(f), maxval(abs(matmul(A, W) - W * spread(lr, 1, 4))) / nrm / EPS)
      end do
      call registra(nome(f), wl(f), wr(f), wo(f), .true.)
      write(output_unit,'(4x,a,a28,a,f8.2,a)') '     ', '', 'residuo LAPACK:', wv(f), ' eps'
    end do
  end subroutine sez_statistico

  !> .true. se a e b non sono identici (NaN compreso)
  pure function diversi_1(a, b) result(d)
    real(wp), intent(in) :: a(:), b(:)
    logical :: d
    d = .not. (maxval(abs(a - b)) <= 0.0_wp)
  end function diversi_1

  pure function diversi_2(a, b) result(d)
    real(wp), intent(in) :: a(:,:), b(:,:)
    logical :: d
    d = .not. (maxval(abs(a - b)) <= 0.0_wp)
  end function diversi_2

  !> max che propaga NaN: se b e' NaN il risultato e' NaN
  elemental function maxv(a, b) result(m)
    real(wp), intent(in) :: a, b
    real(wp) :: m
    if (b > a .or. ieee_is_nan(b)) then
      m = b
    else
      m = a
    end if
  end function maxv

  function i2s(n) result(s)
    integer, intent(in) :: n
    character(len=20) :: s
    write(s, '(i0)') n
    s = adjustl(s)
  end function i2s

end program test_eigen4_sp
