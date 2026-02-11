!-----------------------------------------------------------------------
!Module: QUANTUM (╯°□°)╯︵ ┻━┻
!-----------------------------------------------------------------------
!! By
!!
!! Give an explanation of the subroutines and functions contained in the 
!! module
!!----------------------------------------------------------------------
!! Included subroutines:
!!
!!----------------------------------------------------------------------
!! Included functions:
!!
!-----------------------------------------------------------------------
module quantum

use types
use linear_algebra, only: invert_matrix, matmult

implicit none
private
public sample_box, construct_initial_wavefunction, evolve_wave_function, construct_time_evolution_matrix, &
         expectation_values, construct_time_evolution_matrix_HO

contains

!-----------------------------------------------------------------------
!! Subroutine: sample_box
!-----------------------------------------------------------------------
!! by: Malida Hecht
!!
!! This subroutine creates a discretized box from -L to L, and stores the 
!! discretized x-values in an array.
!!The subroutine also passes dx for use in other subroutines.
!!
!! (╯°□°)╯︵ ┻━┻
!!----------------------------------------------------------------------
!! Input:
!!
!! length       real        Length L of box of length 2L, specified by user
!! n_points     integer     Number of discretized points to divide box length
!-----------------------------------------------------------------------
!! Output:
!! x_vector    array        Array of size n_points containing x-values of the box
!! dx          real         Step size/ interval size
!-----------------------------------------------------------------------
subroutine sample_box(length, n_points, dx, x_vector)

    implicit none 

    REAL(dp),   INTENT(IN)    :: length
    INTEGER,    INTENT(IN)    :: n_points
    REAL(dp),   INTENT(OUT) , ALLOCATABLE  :: x_vector(:)
    INTEGER :: i
    REAL(dp), INTENT(OUT):: dx

    ! Allocate array
    IF (allocated(x_vector)) THEN
        deallocate(x_vector)
        allocate(x_vector(1:n_points))
    ELSE
        allocate(x_vector(1:n_points))
    END IF

    ! construct step size dx
    dx = (2 * length) / (n_points - 1)

    !construct x-vector
    do i = 1, n_points
        x_vector(i) = -length + dx * (i - 1)
    end do
    

end subroutine sample_box

!-----------------------------------------------------------------------
!! Subroutine: construct_initial_wavefunction
!-----------------------------------------------------------------------
!! By: Malida Hecht
!!
!! This subroutine constructs the initial wave function:
!! psi(x,t=0) = (2pi*sigma^2)^(-1/4) exp(- (x-x0)^2/4sigma^2)
!!
!! (╯°□°)╯︵ ┻━┻
!!----------------------------------------------------------------------
!! Input:
!!
!!----------------------------------------------------------------------
!! Output:
!! wave_function array  1 x 2*npoints array containing initialized wave 
!!                      function for real and imaginary components
!!----------------------------------------------------------------------
subroutine construct_initial_wavefunction(width, center, x_vector,wave_function, n_points)
    implicit none
    REAL(dp), INTENT(IN):: x_vector(:), width, center
    REAL(dp), allocatable, INTENT(OUT):: wave_function(:)
    INTEGER, INTENT(IN) :: n_points
    INTEGER :: i
    REAL(dp) :: A

    IF (allocated(wave_function)) THEN
        deallocate(wave_function)
        allocate(wave_function(1: 2*n_points))
    ELSE
        allocate(wave_function(1: 2*n_points))
    END IF

    A = (2._dp * pi * width**2)**(-1._dp/4._dp) 

    DO i = 1, n_points
        wave_function(i) = A * exp(- (x_vector(i) - center)**2 / (4._dp * width**2) )
        wave_function(i + n_points) = 0._dp
    END DO
    

end subroutine construct_initial_wavefunction

!-----------------------------------------------------------------------
!! Subroutine: construct_time_evolution_matrix
!-----------------------------------------------------------------------
!! By: Malida Hecht
!!
!! This subroutine constructs the time evolution matrix
!!----------------------------------------------------------------------
!! Input:
!!
!!----------------------------------------------------------------------
!! Output:
!!
!!----------------------------------------------------------------------
subroutine construct_time_evolution_matrix(delta_t, evolution_matrix, n_points, dx, hbar, mass) 
    implicit none
    REAL(dp), allocatable, INTENT(OUT):: evolution_matrix(:,:)
    REAL(dp), INTENT(IN) :: delta_t, dx, hbar, mass
    INTEGER, INTENT(IN) :: n_points

    REAL(dp), allocatable :: A(:,:), B(:,:), A_inv(:,:)
    INTEGER :: i, j
    REAL(dp) :: c
    ALLOCATE(evolution_matrix(1:2*n_points, 1:2*n_points))
    ALLOCATE(A(1:2*n_points, 1:2*n_points))
    ALLOCATE(B(1:2*n_points, 1:2*n_points))
    ALLOCATE(A_inv(1:2*n_points, 1:2*n_points))

    !Fill matrices with zeroes
    A = 0.0
    B = 0.0
    evolution_matrix = 0.0
    ! Constant 
    c = delta_t / (2._dp * hbar)

    ! Construct Matrices to be multiplied

    ! Create diagonals = 1
    DO i = 1, 2 * n_points
        A(i,i) = 1._dp
        B(i,i) = 1._dp
    END DO

    ! Construct off-diagonal hamiltonian elements

    DO j = 1, n_points
        ! diagonal contribution to hamiltonian
        A(j + n_points, j) =  c * hbar**2._dp / mass / dx**2._dp
        A(j, j + n_points) = -c * hbar**2._dp / mass / dx**2._dp
        B(j + n_points, j) = -c * hbar**2._dp / mass / dx**2._dp
        B(j, j + n_points) =  c * hbar**2._dp / mass / dx**2._dp

    END DO

    DO j = 1, (n_points - 1)
        !  off- diagonal contribution to hamiltonian
        A(j + 1 + n_points, j) =  c * (-0.5_dp * hbar**2._dp) / mass / dx**2._dp
        A(j, j + 1 + n_points) = -c * (-0.5_dp * hbar**2._dp) / mass / dx**2._dp
        B(j + 1 + n_points, j) = -c * (-0.5_dp * hbar**2._dp) / mass / dx**2._dp
        B(j, j + 1 + n_points) =  c * (-0.5_dp * hbar**2._dp) / mass / dx**2._dp

    END DO
   
    ! invert  matrix
    CALL invert_matrix(A, A_inv)

    ! compute evolution matrix = A_inv * B


    CALL matmult(A_inv, B, evolution_matrix)
end subroutine construct_time_evolution_matrix

!-----------------------------------------------------------------------
!! Subroutine: construct_time_evolution_matrix_HO
!-----------------------------------------------------------------------
!! By: Malida Hecht
!!
!! This subroutine constructs the time evolution matrix for the harmonic
!! oscillator
!!----------------------------------------------------------------------
!! Input:
!!
!!----------------------------------------------------------------------
!! Output:
!!
!!----------------------------------------------------------------------
subroutine construct_time_evolution_matrix_HO(delta_t, evolution_matrix, n_points, dx, hbar, &
            mass, x_vector, k_oscillator) 
    implicit none
    REAL(dp), allocatable, INTENT(OUT):: evolution_matrix(:,:)
    REAL(dp), INTENT(IN) :: delta_t, dx, hbar, mass, x_vector(:), k_oscillator
    INTEGER, INTENT(IN) :: n_points

    REAL(dp), allocatable :: A(:,:), B(:,:), A_inv(:,:)

    INTEGER :: i, j
    REAL(dp) :: c
    ALLOCATE(evolution_matrix(1:2*n_points, 1:2*n_points))
    ALLOCATE(A(1:2*n_points, 1:2*n_points))
    ALLOCATE(B(1:2*n_points, 1:2*n_points))
    ALLOCATE(A_inv(1:2*n_points, 1:2*n_points))

    !Fill matrices with zeroes
    A = 0.0
    B = 0.0
    evolution_matrix = 0.0
    ! Constant 
    c = delta_t / (2._dp * hbar)

    ! Construct Matrices to be multiplied

    ! Create diagonals = 1
    DO i = 1, 2 * n_points
        A(i,i) = 1._dp
        B(i,i) = 1._dp
    END DO

    ! Construct off-diagonal hamiltonian elements

    DO j = 1, n_points
        ! diagonal contribution to hamiltonian
        A(j + n_points, j) =  c * ( hbar**2._dp / mass / dx**2._dp + (0.5_dp * k_oscillator * x_vector(j) * x_vector(j)) )
        A(j, j + n_points) = -c * ( hbar**2._dp / mass / dx**2._dp + (0.5_dp * k_oscillator * x_vector(j) * x_vector(j)) )
        B(j + n_points, j) = -c * ( hbar**2._dp / mass / dx**2._dp + (0.5_dp * k_oscillator * x_vector(j) * x_vector(j)) )
        B(j, j + n_points) =  c * ( hbar**2._dp / mass / dx**2._dp + (0.5_dp * k_oscillator * x_vector(j) * x_vector(j)) )
    END DO

    DO j = 1, (n_points - 1)
        !  off- diagonal contribution to hamiltonian
        A(j + 1 + n_points, j) =  c * (-0.5_dp * hbar**2._dp) / mass / dx**2._dp
        A(j, j + 1 + n_points) = -c * (-0.5_dp * hbar**2._dp) / mass / dx**2._dp
        B(j + 1 + n_points, j) = -c * (-0.5_dp * hbar**2._dp) / mass / dx**2._dp
        B(j, j + 1 + n_points) =  c * (-0.5_dp * hbar**2._dp) / mass / dx**2._dp

    END DO
   
    ! invert  matrix
    CALL invert_matrix(A, A_inv)

    ! compute evolution matrix = A_inv * B


    CALL matmult(A_inv, B, evolution_matrix)

end subroutine construct_time_evolution_matrix_HO

!-----------------------------------------------------------------------
!! Subroutine: evolve_wave_function
!-----------------------------------------------------------------------
!! By: Malida Hecht
!!
!! Give an explanation of what the subroutine does
!!----------------------------------------------------------------------
!! Input:
!!
!!----------------------------------------------------------------------
!! Output:
!!
!!----------------------------------------------------------------------
subroutine evolve_wave_function(wave_function, evolution_matrix, time_wave_function, n_points, n_steps)
    implicit none
    REAL(dp), INTENT(IN) :: wave_function(:,:), evolution_matrix(:,:)
    REAL(dp), allocatable, INTENT(OUT) :: time_wave_function(:,:)
    INTEGER, INTENT(IN) :: n_points, n_steps
    
end subroutine evolve_wave_function

!-----------------------------------------------------------------------
!! Subroutine: expectation_values
!-----------------------------------------------------------------------
!! By:
!!
!! Give an explanation of what the subroutine does
!!----------------------------------------------------------------------
!! Input:
!!
!!----------------------------------------------------------------------
!! Output:
!!
!!----------------------------------------------------------------------
subroutine expectation_values()
    implicit none

end subroutine expectation_values
  
end module quantum