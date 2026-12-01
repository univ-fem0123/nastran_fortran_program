module pressure_optimization
    use iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    private

    integer, parameter :: max_model_records = 250000

    type, public :: pressure_element
        integer :: id
        integer :: node_ids(4)
    end type pressure_element

    public :: read_pressure_elements
    public :: calculate_method1_responses
    public :: calculate_method2_responses
    public :: write_method1_response
    public :: calculate_method1_sensitivity
    public :: calculate_method2_sensitivity
    public :: calculate_pressure_updates
    public :: write_pressure_loads
    public :: read_modal_pch

contains

    subroutine read_pressure_elements(path, elements, excluded_count, status, message)
        character(*), intent(in) :: path
        type(pressure_element), allocatable, intent(out) :: elements(:)
        integer, intent(out) :: excluded_count
        integer, intent(out) :: status
        character(*), intent(out) :: message

        integer, allocatable :: constrained_nodes(:)
        type(pressure_element), allocatable :: all_elements(:)
        character(512) :: line
        character(8) :: card
        character(8) :: component_set
        integer :: unit, ios, constrained_node_count, element_count, candidate_count
        integer :: node_id, element_id, node_ids(4), i, j
        logical :: enddata_found, touches_fixed

        status = 0
        message = ''
        excluded_count = 0
        allocate(constrained_nodes(max_model_records), all_elements(max_model_records))
        constrained_node_count = 0
        element_count = 0
        enddata_found = .false.

        open(newunit=unit, file=path, status='old', action='read', iostat=ios)
        if (ios /= 0) then
            call set_error(status, message, 'Cannot open Nastran deck: ' // trim(path))
            return
        end if

        do
            read(unit, '(A)', iostat=ios) line
            if (ios < 0) exit
            if (ios /= 0) then
                close(unit)
                call set_error(status, message, 'Error reading Nastran deck: ' // trim(path))
                return
            end if

            if (index(adjustl(line), 'ENDDATA') == 1) then
                enddata_found = .true.
                exit
            end if

            if (len_trim(line) < 8) cycle
            card = adjustl(line(1:8))
            if (trim(card) == 'SPC1') then
                if (len_trim(line) < 32) then
                    close(unit)
                    call set_error(status, message, 'Incomplete SPC1 card: ' // trim(line))
                    return
                end if
                component_set = adjustl(line(17:24))
                if (.not. valid_component_set(trim(component_set))) then
                    close(unit)
                    call set_error(status, message, 'Invalid SPC1 component field: ' // trim(line))
                    return
                end if
                if (index(component_set, '1') == 0 .and. index(component_set, '2') == 0 .and. &
                    index(component_set, '3') == 0) cycle

                do i = 25, min(len(line) - 7, 72), 8
                    if (len_trim(line(i:i+7)) == 0) cycle
                    call parse_node_id(line(i:i+7), node_id, ios)
                    if (ios /= 0) then
                        close(unit)
                        call set_error(status, message, &
                            'Unsupported SPC1 node field (ranges such as THRU are not supported): ' // trim(line))
                        return
                    end if
                    if (.not. contains_node(constrained_nodes, constrained_node_count, node_id)) then
                        if (constrained_node_count == max_model_records) then
                            close(unit)
                            call set_error(status, message, 'Too many SPC1-constrained GRID points.')
                            return
                        end if
                        constrained_node_count = constrained_node_count + 1
                        constrained_nodes(constrained_node_count) = node_id
                    end if
                end do
            else if (trim(card) == 'SPC' .or. trim(card) == 'SPC*' .or. &
                index(adjustl(line), 'SPC,') == 1) then
                close(unit)
                call set_error(status, message, &
                    'Only fixed-field SPC1 cards are supported for pressure-region detection.')
                return
            end if
        end do
        close(unit)

        if (.not. enddata_found) then
            call set_error(status, message, 'Nastran deck has no ENDDATA card.')
            return
        end if
        if (constrained_node_count == 0) then
            call set_error(status, message, 'No translationally constrained SPC1 GRID points were found.')
            return
        end if

        open(newunit=unit, file=path, status='old', action='read', iostat=ios)
        if (ios /= 0) then
            call set_error(status, message, 'Cannot reopen Nastran deck: ' // trim(path))
            return
        end if

        do
            read(unit, '(A)', iostat=ios) line
            if (ios < 0) exit
            if (ios /= 0) then
                close(unit)
                call set_error(status, message, 'Error reading CQUAD4 cards: ' // trim(path))
                return
            end if
            if (index(adjustl(line), 'ENDDATA') == 1) exit
            if (len_trim(line) < 8) cycle

            card = adjustl(line(1:8))
            if (trim(card) == 'CQUAD4*' .or. index(adjustl(line), 'CQUAD4,') == 1) then
                close(unit)
                call set_error(status, message, &
                    'Only fixed-field small CQUAD4 cards are supported: ' // trim(line))
                return
            end if
            if (trim(card) /= 'CQUAD4') cycle
            if (len_trim(line) < 56) then
                close(unit)
                call set_error(status, message, 'Incomplete CQUAD4 card: ' // trim(line))
                return
            end if
            if (element_count == max_model_records) then
                close(unit)
                call set_error(status, message, 'Too many CQUAD4 elements.')
                return
            end if

            call parse_node_id(line(9:16), element_id, ios)
            if (ios /= 0) then
                close(unit)
                call set_error(status, message, 'Invalid CQUAD4 EID: ' // trim(line))
                return
            end if
            do j = 1, 4
                call parse_node_id(line(25 + (j-1)*8:32 + (j-1)*8), node_ids(j), ios)
                if (ios /= 0) then
                    close(unit)
                    call set_error(status, message, 'Invalid CQUAD4 GRID reference: ' // trim(line))
                    return
                end if
            end do

            do i = 1, element_count
                if (all_elements(i)%id == element_id) then
                    close(unit)
                    call set_error(status, message, 'Duplicate CQUAD4 EID: ' // integer_text(element_id))
                    return
                end if
            end do
            element_count = element_count + 1
            all_elements(element_count)%id = element_id
            all_elements(element_count)%node_ids = node_ids
        end do
        close(unit)

        if (element_count == 0) then
            call set_error(status, message, 'No CQUAD4 cards were found.')
            return
        end if

        candidate_count = 0
        excluded_count = 0
        do i = 1, element_count
            touches_fixed = .false.
            do j = 1, 4
                if (contains_node(constrained_nodes, constrained_node_count, all_elements(i)%node_ids(j))) then
                    touches_fixed = .true.
                    exit
                end if
            end do
            if (touches_fixed) then
                excluded_count = excluded_count + 1
            else
                candidate_count = candidate_count + 1
            end if
        end do

        if (candidate_count == 0) then
            call set_error(status, message, 'No CQUAD4 elements remain after excluding constrained nodes.')
            return
        end if

        allocate(elements(candidate_count))
        candidate_count = 0
        do i = 1, element_count
            touches_fixed = .false.
            do j = 1, 4
                if (contains_node(constrained_nodes, constrained_node_count, all_elements(i)%node_ids(j))) then
                    touches_fixed = .true.
                    exit
                end if
            end do
            if (touches_fixed) cycle
            candidate_count = candidate_count + 1
            elements(candidate_count) = all_elements(i)
        end do
    end subroutine read_pressure_elements

    subroutine calculate_method1_responses(eigenvalues, modal_compliance, damper_mode_y, omega, &
        damper_coefficients, alpha, beta, guzai, yita1, status, message)
        real(real64), intent(in) :: eigenvalues(:), modal_compliance(:), damper_mode_y(:,:)
        real(real64), intent(in) :: omega(:), damper_coefficients(:), alpha, beta
        complex(real64), intent(out) :: guzai(:,:), yita1(:,:)
        integer, intent(out) :: status
        character(*), intent(out) :: message

        complex(real64), allocatable :: matrix(:,:), rhs(:), solution(:), denominator(:)
        complex(real64) :: coefficient, response_term
        integer :: mode_count, frequency_count, damper_count
        integer :: frequency_index, mode_index, damper_index, other_damper

        status = 0
        message = ''
        guzai = cmplx(0.0_real64, 0.0_real64, kind=real64)
        yita1 = cmplx(0.0_real64, 0.0_real64, kind=real64)
        mode_count = size(eigenvalues)
        frequency_count = size(omega)
        damper_count = size(damper_coefficients)

        if (mode_count == 0 .or. frequency_count == 0) then
            call set_error(status, message, 'METHOD=1 requires modes and frequency samples.')
            return
        end if
        if (size(modal_compliance) /= mode_count .or. size(damper_mode_y, 2) /= mode_count .or. &
            size(damper_mode_y, 1) /= damper_count) then
            call set_error(status, message, 'METHOD=1 modal and damper array dimensions do not match.')
            return
        end if
        if (size(guzai, 1) /= mode_count .or. size(guzai, 2) /= frequency_count .or. &
            size(yita1, 1) /= mode_count .or. size(yita1, 2) /= frequency_count) then
            call set_error(status, message, 'METHOD=1 response array dimensions do not match.')
            return
        end if
        if (.not. all(ieee_is_finite(eigenvalues)) .or. &
            .not. all(ieee_is_finite(modal_compliance)) .or. &
            .not. all(ieee_is_finite(damper_mode_y)) .or. &
            .not. all(ieee_is_finite(omega)) .or. &
            .not. all(ieee_is_finite(damper_coefficients)) .or. &
            .not. ieee_is_finite(alpha) .or. .not. ieee_is_finite(beta)) then
            call set_error(status, message, 'METHOD=1 inputs contain a non-finite value.')
            return
        end if

        allocate(denominator(mode_count))
        if (damper_count > 0) then
            allocate(matrix(damper_count, damper_count), rhs(damper_count), solution(damper_count))
        end if

        do frequency_index = 1, frequency_count
            do mode_index = 1, mode_count
                denominator(mode_index) = cmplx(eigenvalues(mode_index) - omega(frequency_index)**2, &
                    omega(frequency_index) * (beta * eigenvalues(mode_index) + alpha), kind=real64)
                if (abs(denominator(mode_index)) <= tiny(1.0_real64)) then
                    call set_error(status, message, 'METHOD=1 modal denominator is zero at a sampled frequency.')
                    return
                end if
            end do

            if (damper_count == 0) then
                do mode_index = 1, mode_count
                    guzai(mode_index, frequency_index) = modal_compliance(mode_index) / denominator(mode_index)
                    yita1(mode_index, frequency_index) = &
                        0.5_real64 * eigenvalues(mode_index) * conjg(guzai(mode_index, frequency_index)) / &
                        denominator(mode_index)
                end do
                cycle
            end if

            matrix = cmplx(0.0_real64, 0.0_real64, kind=real64)
            do damper_index = 1, damper_count
                do other_damper = 1, damper_count
                    do mode_index = 1, mode_count
                        coefficient = cmplx(0.0_real64, omega(frequency_index) * &
                            damper_coefficients(damper_index), kind=real64)
                        matrix(damper_index, other_damper) = matrix(damper_index, other_damper) + &
                            damper_mode_y(damper_index, mode_index) * &
                            damper_mode_y(other_damper, mode_index) * coefficient / denominator(mode_index)
                    end do
                    if (damper_index == other_damper) then
                        matrix(damper_index, other_damper) = matrix(damper_index, other_damper) + &
                            cmplx(1.0_real64, 0.0_real64, kind=real64)
                    end if
                end do
                rhs(damper_index) = cmplx(0.0_real64, 0.0_real64, kind=real64)
                do mode_index = 1, mode_count
                    rhs(damper_index) = rhs(damper_index) + &
                        modal_compliance(mode_index) * damper_mode_y(damper_index, mode_index) / &
                        denominator(mode_index)
                end do
            end do

            call solve_complex_system(matrix, rhs, solution, status, message)
            if (status /= 0) return

            do mode_index = 1, mode_count
                response_term = cmplx(0.0_real64, 0.0_real64, kind=real64)
                do damper_index = 1, damper_count
                    coefficient = cmplx(0.0_real64, omega(frequency_index) * &
                        damper_coefficients(damper_index), kind=real64)
                    response_term = response_term + coefficient * &
                        damper_mode_y(damper_index, mode_index) * solution(damper_index)
                end do
                guzai(mode_index, frequency_index) = &
                    (modal_compliance(mode_index) - response_term) / denominator(mode_index)
            end do

            do damper_index = 1, damper_count
                rhs(damper_index) = cmplx(0.0_real64, 0.0_real64, kind=real64)
                do mode_index = 1, mode_count
                    rhs(damper_index) = rhs(damper_index) + &
                        0.5_real64 * eigenvalues(mode_index) * &
                        conjg(guzai(mode_index, frequency_index)) * &
                        damper_mode_y(damper_index, mode_index) / denominator(mode_index)
                end do
            end do

            call solve_complex_system(matrix, rhs, solution, status, message)
            if (status /= 0) return

            do mode_index = 1, mode_count
                response_term = cmplx(0.0_real64, 0.0_real64, kind=real64)
                do damper_index = 1, damper_count
                    coefficient = cmplx(0.0_real64, omega(frequency_index) * &
                        damper_coefficients(damper_index), kind=real64)
                    response_term = response_term + coefficient * &
                        damper_mode_y(damper_index, mode_index) * solution(damper_index)
                end do
                yita1(mode_index, frequency_index) = &
                    (0.5_real64 * eigenvalues(mode_index) * conjg(guzai(mode_index, frequency_index)) - &
                    response_term) / denominator(mode_index)
            end do
        end do

        if (.not. all(ieee_is_finite(real(guzai, kind=real64))) .or. &
            .not. all(ieee_is_finite(aimag(guzai))) .or. &
            .not. all(ieee_is_finite(real(yita1, kind=real64))) .or. &
            .not. all(ieee_is_finite(aimag(yita1)))) then
            call set_error(status, message, 'METHOD=1 response calculation produced a non-finite value.')
        end if
    end subroutine calculate_method1_responses

    subroutine calculate_method2_responses(eigenvalues, modal_compliance, damper_mode_y, omega, &
        damper_coefficients, alpha, beta, guzai, yita2, status, message)
        real(real64), intent(in) :: eigenvalues(:), modal_compliance(:), damper_mode_y(:,:)
        real(real64), intent(in) :: omega(:), damper_coefficients(:), alpha, beta
        complex(real64), intent(out) :: guzai(:,:), yita2(:,:)
        integer, intent(out) :: status
        character(*), intent(out) :: message

        complex(real64), allocatable :: yita1(:,:), matrix(:,:), rhs(:), solution(:), denominator(:)
        complex(real64) :: coefficient, response_term
        integer :: mode_count, frequency_count, damper_count
        integer :: frequency_index, mode_index, damper_index, other_damper

        status = 0
        message = ''
        mode_count = size(eigenvalues)
        frequency_count = size(omega)
        damper_count = size(damper_coefficients)
        if (size(yita2,1) /= mode_count .or. size(yita2,2) /= frequency_count) then
            call set_error(status, message, 'METHOD=2 adjoint response dimensions do not match.')
            return
        end if
        allocate(yita1(mode_count,frequency_count))
        call calculate_method1_responses(eigenvalues, modal_compliance, damper_mode_y, omega, &
            damper_coefficients, alpha, beta, guzai, yita1, status, message)
        if (status /= 0) return

        yita2 = cmplx(0.0_real64, 0.0_real64, kind=real64)
        allocate(denominator(mode_count))
        if (damper_count > 0) then
            allocate(matrix(damper_count,damper_count), rhs(damper_count), solution(damper_count))
        end if

        do frequency_index = 1, frequency_count
            do mode_index = 1, mode_count
                denominator(mode_index) = cmplx(eigenvalues(mode_index) - omega(frequency_index)**2, &
                    omega(frequency_index) * (beta * eigenvalues(mode_index) + alpha), kind=real64)
                if (abs(denominator(mode_index)) <= tiny(1.0_real64)) then
                    call set_error(status, message, 'METHOD=2 modal denominator is zero at a sampled frequency.')
                    return
                end if
            end do

            if (damper_count == 0) then
                do mode_index = 1, mode_count
                    yita2(mode_index,frequency_index) = &
                        0.5_real64 * omega(frequency_index)**2 * &
                        conjg(guzai(mode_index,frequency_index)) / denominator(mode_index)
                end do
                cycle
            end if

            matrix = cmplx(0.0_real64, 0.0_real64, kind=real64)
            do damper_index = 1, damper_count
                do other_damper = 1, damper_count
                    do mode_index = 1, mode_count
                        coefficient = cmplx(0.0_real64, omega(frequency_index) * &
                            damper_coefficients(damper_index), kind=real64)
                        matrix(damper_index,other_damper) = matrix(damper_index,other_damper) + &
                            damper_mode_y(damper_index,mode_index) * &
                            damper_mode_y(other_damper,mode_index) * coefficient / denominator(mode_index)
                    end do
                    if (damper_index == other_damper) then
                        matrix(damper_index,other_damper) = &
                            matrix(damper_index,other_damper) + cmplx(1.0_real64, 0.0_real64, kind=real64)
                    end if
                end do
                rhs(damper_index) = cmplx(0.0_real64, 0.0_real64, kind=real64)
                do mode_index = 1, mode_count
                    rhs(damper_index) = rhs(damper_index) + &
                        0.5_real64 * omega(frequency_index)**2 * &
                        conjg(guzai(mode_index,frequency_index)) * &
                        damper_mode_y(damper_index,mode_index) / denominator(mode_index)
                end do
            end do
            call solve_complex_system(matrix, rhs, solution, status, message)
            if (status /= 0) return

            do mode_index = 1, mode_count
                response_term = cmplx(0.0_real64, 0.0_real64, kind=real64)
                do damper_index = 1, damper_count
                    coefficient = cmplx(0.0_real64, omega(frequency_index) * &
                        damper_coefficients(damper_index), kind=real64)
                    response_term = response_term + coefficient * &
                        damper_mode_y(damper_index,mode_index) * solution(damper_index)
                end do
                yita2(mode_index,frequency_index) = &
                    (0.5_real64 * omega(frequency_index)**2 * &
                    conjg(guzai(mode_index,frequency_index)) - response_term) / denominator(mode_index)
            end do
        end do

        if (.not. all(ieee_is_finite(real(yita2, kind=real64))) .or. &
            .not. all(ieee_is_finite(aimag(yita2)))) then
            call set_error(status, message, 'METHOD=2 adjoint response calculation produced a non-finite value.')
        end if
    end subroutine calculate_method2_responses

    subroutine write_method1_response(path, omega, eigenvalues, response_modes, guzai, status, message, &
        response_grid, reference_omega)
        character(*), intent(in) :: path
        real(real64), intent(in) :: omega(:), eigenvalues(:), response_modes(:)
        complex(real64), intent(in) :: guzai(:,:)
        integer, intent(out) :: status
        character(*), intent(out) :: message
        integer, intent(in), optional :: response_grid
        real(real64), intent(in), optional :: reference_omega

        real(real64), parameter :: pi = acos(-1.0_real64)
        real(real64) :: strain_energy, kinetic_energy, amplitude
        real(real64), allocatable :: strain(:), kinetic(:), displacement(:)
        integer :: i, unit, ios, close_status
        character(32) :: response_grid_text

        status = 0
        message = ''
        response_grid_text = '151'
        if (present(response_grid)) then
            if (response_grid <= 0) then
                call set_error(status, message, 'Response GRID ID must be positive.')
                return
            end if
            if (present(reference_omega)) then
                if (.not. ieee_is_finite(reference_omega) .or. reference_omega <= 0.0_real64) then
                    call set_error(status, message, 'Reference angular frequency must be finite and positive.')
                    return
                end if
            end if
            response_grid_text = integer_text(response_grid)
        end if
        if (size(omega) == 0 .or. size(eigenvalues) == 0 .or. &
            size(response_modes) /= size(eigenvalues) .or. size(guzai,1) /= size(eigenvalues) .or. &
            size(guzai,2) /= size(omega)) then
            call set_error(status, message, 'Final response array dimensions do not match.')
            return
        end if
        if (.not. all(ieee_is_finite(omega)) .or. any(omega < 0.0_real64) .or. &
            .not. all(ieee_is_finite(eigenvalues)) .or. any(eigenvalues <= 0.0_real64) .or. &
            .not. all(ieee_is_finite(response_modes)) .or. &
            .not. all(ieee_is_finite(real(guzai, kind=real64))) .or. .not. all(ieee_is_finite(aimag(guzai)))) then
            call set_error(status, message, 'Final response inputs contain invalid values.')
            return
        end if

        allocate(strain(size(omega)), kinetic(size(omega)), displacement(size(omega)))
        do i = 1, size(omega)
            strain_energy = 0.5_real64 * sum(eigenvalues * abs(guzai(:,i))**2)
            kinetic_energy = 0.5_real64 * omega(i)**2 * sum(abs(guzai(:,i))**2)
            amplitude = abs(sum(response_modes * guzai(:,i)))
            if (.not. ieee_is_finite(strain_energy) .or. .not. ieee_is_finite(kinetic_energy) .or. &
                .not. ieee_is_finite(amplitude)) then
                call set_error(status, message, 'Final response calculation produced a non-finite value.')
                return
            end if
            strain(i) = strain_energy
            kinetic(i) = kinetic_energy
            displacement(i) = amplitude
        end do
        open(newunit=unit, file=path, status='new', action='write', iostat=ios)
        if (ios /= 0) then
            call set_error(status, message, 'Cannot create final response CSV: ' // trim(path))
            return
        end if
        if (present(reference_omega)) then
            write(unit, '(A)', iostat=ios) &
                'frequency_ratio,frequency_cycles_per_time_unit,omega_rad_per_time_unit,' // &
                'strain_energy,kinetic_energy,grid_' // trim(response_grid_text) // '_y_amplitude'
        else
            write(unit, '(A)', iostat=ios) &
                'frequency_hz,omega_rad_s,strain_energy,kinetic_energy,grid_' // trim(response_grid_text) // '_y_amplitude'
        end if
        if (ios == 0) then
            do i = 1, size(omega)
                if (present(reference_omega)) then
                    write(unit, '(ES24.16E3,5(",",ES24.16E3))', iostat=ios) &
                        omega(i) / reference_omega, omega(i) / (2.0_real64 * pi), &
                        omega(i), strain(i), kinetic(i), displacement(i)
                else
                    write(unit, '(ES24.16E3,4(",",ES24.16E3))', iostat=ios) &
                        omega(i) / (2.0_real64 * pi), omega(i), strain(i), kinetic(i), displacement(i)
                end if
                if (ios /= 0) exit
            end do
        end if
        close(unit, iostat=close_status)
        if (ios /= 0 .or. close_status /= 0) then
            call set_error(status, message, 'Could not write final response CSV: ' // trim(path))
        end if
    end subroutine write_method1_response

    subroutine calculate_method1_sensitivity(elements, grid_ids, mode_vectors, modal_stress, modal_strain, &
        weights, omega, guzai, yita1, density, alpha, beta, sensitivity, status, message)
        type(pressure_element), intent(in) :: elements(:)
        integer, intent(in) :: grid_ids(:)
        real(real64), intent(in) :: mode_vectors(:,:,:), modal_stress(:,:,:), modal_strain(:,:,:)
        real(real64), intent(in) :: weights(:), omega(:), density, alpha, beta
        complex(real64), intent(in) :: guzai(:,:), yita1(:,:)
        real(real64), intent(out) :: sensitivity(:,:)
        integer, intent(out) :: status
        character(*), intent(out) :: message

        integer, allocatable :: element_grid_indices(:,:)
        integer :: element_count, mode_count, frequency_count
        integer :: element_index, corner_index, grid_index, mode_index, frequency_index, component
        complex(real64) :: stress_response(6), conjugate_strain_response(6), adjoint_strain_response(6)
        complex(real64) :: mode_response(3), adjoint_mode_response(3), product_value
        real(real64) :: frequency_sensitivity

        status = 0
        message = ''
        sensitivity = 0.0_real64
        element_count = size(elements)
        mode_count = size(mode_vectors, 2)
        frequency_count = size(omega)

        if (element_count == 0 .or. size(grid_ids) == 0 .or. mode_count == 0 .or. frequency_count == 0) then
            call set_error(status, message, 'METHOD=1 sensitivity requires elements, grids, modes, and frequencies.')
            return
        end if
        if (size(mode_vectors, 1) /= size(grid_ids) .or. size(mode_vectors, 3) /= 3 .or. &
            size(modal_stress, 1) /= element_count .or. size(modal_stress, 2) /= mode_count .or. &
            size(modal_stress, 3) /= 6 .or. size(modal_strain, 1) /= element_count .or. &
            size(modal_strain, 2) /= mode_count .or. size(modal_strain, 3) /= 6) then
            call set_error(status, message, 'METHOD=1 stress, strain, or mode-vector dimensions do not match.')
            return
        end if
        if (size(weights) /= frequency_count .or. size(guzai, 1) /= mode_count .or. &
            size(guzai, 2) /= frequency_count .or. size(yita1, 1) /= mode_count .or. &
            size(yita1, 2) /= frequency_count .or. size(sensitivity, 1) /= element_count .or. &
            size(sensitivity, 2) /= 4) then
            call set_error(status, message, 'METHOD=1 frequency or sensitivity dimensions do not match.')
            return
        end if
        if (.not. ieee_is_finite(density) .or. .not. ieee_is_finite(alpha) .or. &
            .not. ieee_is_finite(beta) .or. .not. all(ieee_is_finite(mode_vectors)) .or. &
            .not. all(ieee_is_finite(modal_stress)) .or. .not. all(ieee_is_finite(modal_strain)) .or. &
            .not. all(ieee_is_finite(weights)) .or. .not. all(ieee_is_finite(omega)) .or. &
            .not. all(ieee_is_finite(real(guzai, kind=real64))) .or. &
            .not. all(ieee_is_finite(aimag(guzai))) .or. &
            .not. all(ieee_is_finite(real(yita1, kind=real64))) .or. &
            .not. all(ieee_is_finite(aimag(yita1)))) then
            call set_error(status, message, 'METHOD=1 sensitivity inputs contain a non-finite value.')
            return
        end if

        allocate(element_grid_indices(element_count, 4))
        do element_index = 1, element_count
            do corner_index = 1, 4
                grid_index = find_grid_index(grid_ids, elements(element_index)%node_ids(corner_index))
                if (grid_index == 0) then
                    call set_error(status, message, 'CQUAD4 GRID ID is missing from modal vectors: ' // &
                        integer_text(elements(element_index)%node_ids(corner_index)))
                    return
                end if
                element_grid_indices(element_index, corner_index) = grid_index
            end do
        end do

        do element_index = 1, element_count
            do corner_index = 1, 4
                do frequency_index = 1, frequency_count
                    stress_response = cmplx(0.0_real64, 0.0_real64, kind=real64)
                    conjugate_strain_response = cmplx(0.0_real64, 0.0_real64, kind=real64)
                    adjoint_strain_response = cmplx(0.0_real64, 0.0_real64, kind=real64)
                    do mode_index = 1, mode_count
                        do component = 1, 6
                            stress_response(component) = stress_response(component) + &
                                guzai(mode_index, frequency_index) * modal_stress(element_index, mode_index, component)
                            conjugate_strain_response(component) = conjugate_strain_response(component) + &
                                conjg(guzai(mode_index, frequency_index)) * &
                                modal_strain(element_index, mode_index, component)
                            adjoint_strain_response(component) = adjoint_strain_response(component) + &
                                yita1(mode_index, frequency_index) * modal_strain(element_index, mode_index, component)
                        end do
                    end do

                    frequency_sensitivity = 0.0_real64
                    do component = 1, 6
                        frequency_sensitivity = frequency_sensitivity + &
                            0.5_real64 * real(stress_response(component) * &
                            conjugate_strain_response(component), kind=real64)
                        product_value = stress_response(component) * adjoint_strain_response(component)
                        frequency_sensitivity = frequency_sensitivity - &
                            2.0_real64 * real(product_value, kind=real64) + &
                            2.0_real64 * omega(frequency_index) * beta * aimag(product_value)
                    end do

                    grid_index = element_grid_indices(element_index, corner_index)
                    mode_response = cmplx(0.0_real64, 0.0_real64, kind=real64)
                    adjoint_mode_response = cmplx(0.0_real64, 0.0_real64, kind=real64)
                    do mode_index = 1, mode_count
                        mode_response = mode_response + guzai(mode_index, frequency_index) * &
                            mode_vectors(grid_index, mode_index, :)
                        adjoint_mode_response = adjoint_mode_response + yita1(mode_index, frequency_index) * &
                            mode_vectors(grid_index, mode_index, :)
                    end do
                    do component = 1, 3
                        product_value = mode_response(component) * adjoint_mode_response(component)
                        frequency_sensitivity = frequency_sensitivity + &
                            2.0_real64 * omega(frequency_index)**2 * density * real(product_value, kind=real64) + &
                            2.0_real64 * omega(frequency_index) * alpha * density * aimag(product_value)
                    end do

                    sensitivity(element_index, corner_index) = sensitivity(element_index, corner_index) + &
                        weights(frequency_index) * frequency_sensitivity
                end do
            end do
        end do

        if (.not. all(ieee_is_finite(sensitivity))) then
            call set_error(status, message, 'METHOD=1 sensitivity calculation produced a non-finite value.')
        end if
    end subroutine calculate_method1_sensitivity

    subroutine calculate_method2_sensitivity(elements, grid_ids, mode_vectors, modal_stress, modal_strain, &
        weights, omega, guzai, yita2, density, alpha, beta, sensitivity, status, message, reference_cumulative)
        type(pressure_element), intent(in) :: elements(:)
        integer, intent(in) :: grid_ids(:)
        real(real64), intent(in) :: mode_vectors(:,:,:), modal_stress(:,:,:), modal_strain(:,:,:)
        real(real64), intent(in) :: weights(:), omega(:), density, alpha, beta
        complex(real64), intent(in) :: guzai(:,:), yita2(:,:)
        real(real64), intent(out) :: sensitivity(:,:)
        integer, intent(out) :: status
        character(*), intent(out) :: message
        logical, intent(in), optional :: reference_cumulative

        integer, allocatable :: element_grid_indices(:,:)
        integer :: element_count, mode_count, frequency_count
        integer :: element_index, corner_index, grid_index, mode_index, frequency_index, component
        complex(real64) :: stress_response(6), adjoint_strain_response(6)
        complex(real64) :: mode_response(3), adjoint_mode_response(3), product_value
        real(real64) :: frequency_sensitivity, cumulative_sensitivity
        logical :: cumulative

        status = 0
        message = ''
        cumulative = .false.
        if (present(reference_cumulative)) cumulative = reference_cumulative
        sensitivity = 0.0_real64
        element_count = size(elements)
        mode_count = size(mode_vectors,2)
        frequency_count = size(omega)
        if (element_count == 0 .or. size(grid_ids) == 0 .or. mode_count == 0 .or. frequency_count == 0) then
            call set_error(status, message, 'METHOD=2 sensitivity requires elements, grids, modes, and frequencies.')
            return
        end if
        if (size(mode_vectors,1) /= size(grid_ids) .or. size(mode_vectors,3) /= 3 .or. &
            size(modal_stress,1) /= element_count .or. size(modal_stress,2) /= mode_count .or. &
            size(modal_stress,3) /= 6 .or. size(modal_strain,1) /= element_count .or. &
            size(modal_strain,2) /= mode_count .or. size(modal_strain,3) /= 6) then
            call set_error(status, message, 'METHOD=2 stress, strain, or mode-vector dimensions do not match.')
            return
        end if
        if (size(weights) /= frequency_count .or. size(guzai,1) /= mode_count .or. &
            size(guzai,2) /= frequency_count .or. size(yita2,1) /= mode_count .or. &
            size(yita2,2) /= frequency_count .or. size(sensitivity,1) /= element_count .or. &
            size(sensitivity,2) /= 4) then
            call set_error(status, message, 'METHOD=2 frequency or sensitivity dimensions do not match.')
            return
        end if
        if (.not. ieee_is_finite(density) .or. .not. ieee_is_finite(alpha) .or. &
            .not. ieee_is_finite(beta) .or. .not. all(ieee_is_finite(mode_vectors)) .or. &
            .not. all(ieee_is_finite(modal_stress)) .or. .not. all(ieee_is_finite(modal_strain)) .or. &
            .not. all(ieee_is_finite(weights)) .or. .not. all(ieee_is_finite(omega)) .or. &
            .not. all(ieee_is_finite(real(guzai, kind=real64))) .or. &
            .not. all(ieee_is_finite(aimag(guzai))) .or. &
            .not. all(ieee_is_finite(real(yita2, kind=real64))) .or. &
            .not. all(ieee_is_finite(aimag(yita2)))) then
            call set_error(status, message, 'METHOD=2 sensitivity inputs contain a non-finite value.')
            return
        end if

        allocate(element_grid_indices(element_count,4))
        do element_index = 1, element_count
            do corner_index = 1, 4
                grid_index = find_grid_index(grid_ids, elements(element_index)%node_ids(corner_index))
                if (grid_index == 0) then
                    call set_error(status, message, 'CQUAD4 GRID ID is missing from modal vectors: ' // &
                        integer_text(elements(element_index)%node_ids(corner_index)))
                    return
                end if
                element_grid_indices(element_index,corner_index) = grid_index
            end do
        end do

        do element_index = 1, element_count
            do corner_index = 1, 4
                grid_index = element_grid_indices(element_index,corner_index)
                cumulative_sensitivity = 0.0_real64
                do frequency_index = 1, frequency_count
                    stress_response = cmplx(0.0_real64, 0.0_real64, kind=real64)
                    adjoint_strain_response = cmplx(0.0_real64, 0.0_real64, kind=real64)
                    mode_response = cmplx(0.0_real64, 0.0_real64, kind=real64)
                    adjoint_mode_response = cmplx(0.0_real64, 0.0_real64, kind=real64)
                    do mode_index = 1, mode_count
                        do component = 1, 6
                            stress_response(component) = stress_response(component) + &
                                guzai(mode_index,frequency_index) * modal_stress(element_index,mode_index,component)
                            adjoint_strain_response(component) = adjoint_strain_response(component) + &
                                yita2(mode_index,frequency_index) * modal_strain(element_index,mode_index,component)
                        end do
                        do component = 1, 3
                            mode_response(component) = mode_response(component) + &
                                guzai(mode_index,frequency_index) * mode_vectors(grid_index,mode_index,component)
                            adjoint_mode_response(component) = adjoint_mode_response(component) + &
                                yita2(mode_index,frequency_index) * mode_vectors(grid_index,mode_index,component)
                        end do
                    end do

                    frequency_sensitivity = 0.0_real64
                    do component = 1, 6
                        product_value = stress_response(component) * adjoint_strain_response(component)
                        frequency_sensitivity = frequency_sensitivity - &
                            2.0_real64 * real(product_value, kind=real64) + &
                            2.0_real64 * omega(frequency_index) * beta * aimag(product_value)
                    end do
                    do component = 1, 3
                        frequency_sensitivity = frequency_sensitivity + &
                            0.5_real64 * omega(frequency_index)**2 * density * &
                            abs(mode_response(component))**2
                        product_value = mode_response(component) * adjoint_mode_response(component)
                        frequency_sensitivity = frequency_sensitivity + &
                            2.0_real64 * omega(frequency_index)**2 * density * &
                            real(product_value, kind=real64) + &
                            2.0_real64 * omega(frequency_index) * alpha * density * aimag(product_value)
                    end do
                    if (cumulative) then
                        cumulative_sensitivity = cumulative_sensitivity + frequency_sensitivity
                        sensitivity(element_index,corner_index) = sensitivity(element_index,corner_index) + &
                            weights(frequency_index) * cumulative_sensitivity
                    else
                        sensitivity(element_index,corner_index) = sensitivity(element_index,corner_index) + &
                            weights(frequency_index) * frequency_sensitivity
                    end if
                end do
            end do
        end do
        if (.not. all(ieee_is_finite(sensitivity))) then
            call set_error(status, message, 'METHOD=2 sensitivity calculation produced a non-finite value.')
        end if
    end subroutine calculate_method2_sensitivity

    subroutine calculate_pressure_updates(sensitivity, pressure_scale, update_ratio, mass_control, &
        pressure, status, message)
        real(real64), intent(in) :: sensitivity(:,:)
        real(real64), intent(in) :: pressure_scale, update_ratio, mass_control
        real(real64), intent(out) :: pressure(:,:)
        integer, intent(out) :: status
        character(*), intent(out) :: message

        real(real64) :: sensitivity_min, sensitivity_max, sensitivity_mean, sensitivity_range
        real(real64) :: scale

        status = 0
        message = ''
        if (size(sensitivity, 2) /= 4) then
            call set_error(status, message, 'Sensitivity data must contain four corner values per element.')
            return
        end if
        if (size(pressure, 1) /= size(sensitivity, 1) .or. size(pressure, 2) /= 4) then
            call set_error(status, message, 'Pressure and sensitivity array dimensions do not match.')
            return
        end if
        if (size(sensitivity, 1) == 0) then
            call set_error(status, message, 'No sensitivity values were supplied.')
            return
        end if
        if (.not. ieee_is_finite(pressure_scale) .or. .not. ieee_is_finite(update_ratio) .or. &
            .not. ieee_is_finite(mass_control)) then
            call set_error(status, message, 'Pressure-update parameters must be finite.')
            return
        end if
        if (.not. all(ieee_is_finite(sensitivity))) then
            call set_error(status, message, 'Sensitivity data contains a non-finite value.')
            return
        end if

        sensitivity_min = minval(sensitivity)
        sensitivity_max = maxval(sensitivity)
        sensitivity_range = sensitivity_max - sensitivity_min
        if (.not. ieee_is_finite(sensitivity_range)) then
            call set_error(status, message, 'Sensitivity range overflowed.')
            return
        end if
        scale = max(1.0_real64, abs(sensitivity_min), abs(sensitivity_max))
        if (sensitivity_range <= 100.0_real64 * epsilon(scale) * scale) then
            call set_error(status, message, &
                'Sensitivity range is zero or numerically negligible; the reference update is undefined.')
            return
        end if

        sensitivity_mean = sum(sensitivity) / real(size(sensitivity), real64)
        if (.not. ieee_is_finite(sensitivity_mean)) then
            call set_error(status, message, 'Sensitivity mean overflowed.')
            return
        end if
        pressure = -(pressure_scale * update_ratio) * &
            ((sensitivity - sensitivity_mean) / sensitivity_range - 0.25_real64 * mass_control)
        if (.not. all(ieee_is_finite(pressure))) then
            call set_error(status, message, 'Pressure update produced a non-finite value.')
            return
        end if
    end subroutine calculate_pressure_updates

    subroutine write_pressure_loads(template_path, output_path, load_set_id, elements, pressure, status, message)
        character(*), intent(in) :: template_path, output_path
        integer, intent(in) :: load_set_id
        type(pressure_element), intent(in) :: elements(:)
        real(real64), intent(in) :: pressure(:,:)
        integer, intent(out) :: status
        character(*), intent(out) :: message

        logical, allocatable :: element_seen(:)
        character(512) :: line
        character(8) :: card, pressure_fields(4)
        character(80) :: output_line
        integer :: input_unit, output_unit, ios, sid, element_id
        integer :: element_index, matching_load_count, load_count, i
        logical :: enddata_found, pressure_line

        status = 0
        message = ''
        if (load_set_id <= 0) then
            call set_error(status, message, 'PLOAD4 load-set ID must be positive.')
            return
        end if
        if (size(elements) == 0 .or. size(pressure, 1) /= size(elements) .or. size(pressure, 2) /= 4) then
            call set_error(status, message, 'PLOAD4 pressure dimensions do not match the element list.')
            return
        end if
        if (.not. all(ieee_is_finite(pressure))) then
            call set_error(status, message, 'PLOAD4 pressure values contain a non-finite value.')
            return
        end if
        allocate(element_seen(size(elements)))
        element_seen = .false.

        open(newunit=input_unit, file=template_path, status='old', action='read', iostat=ios)
        if (ios /= 0) then
            call set_error(status, message, 'Cannot open static DAT template: ' // trim(template_path))
            return
        end if
        matching_load_count = 0
        enddata_found = .false.
        do
            read(input_unit, '(A)', iostat=ios) line
            if (ios < 0) exit
            if (ios /= 0) then
                close(input_unit)
                call set_error(status, message, 'Error reading static DAT template: ' // trim(template_path))
                return
            end if
            if (index(adjustl(line), 'ENDDATA') == 1) then
                enddata_found = .true.
                exit
            end if
            if (len_trim(line) < 24) cycle
            card = adjustl(line(1:8))
            if (trim(card) /= 'PLOAD4') cycle

            read(line(9:16), *, iostat=ios) sid
            if (ios /= 0) then
                close(input_unit)
                call set_error(status, message, 'Invalid PLOAD4 load-set ID: ' // trim(line))
                return
            end if
            if (sid /= load_set_id) cycle
            read(line(17:24), *, iostat=ios) element_id
            if (ios /= 0) then
                close(input_unit)
                call set_error(status, message, 'Invalid PLOAD4 element ID: ' // trim(line))
                return
            end if
            element_index = find_element_index(elements, element_id)
            if (element_index == 0) then
                close(input_unit)
                call set_error(status, message, 'PLOAD4 template contains an unexpected EID: ' // &
                    integer_text(element_id))
                return
            end if
            if (element_seen(element_index)) then
                close(input_unit)
                call set_error(status, message, 'Duplicate PLOAD4 EID in static DAT template: ' // &
                    integer_text(element_id))
                return
            end if
            element_seen(element_index) = .true.
            matching_load_count = matching_load_count + 1
        end do
        close(input_unit)

        if (.not. enddata_found) then
            call set_error(status, message, 'Static DAT template has no ENDDATA card.')
            return
        end if
        if (matching_load_count /= size(elements) .or. .not. all(element_seen)) then
            call set_error(status, message, &
                'Static DAT template must contain exactly one PLOAD4 per pressure-target element.')
            return
        end if

        open(newunit=output_unit, file=output_path, status='new', action='write', iostat=ios)
        if (ios /= 0) then
            call set_error(status, message, 'Cannot create updated static DAT: ' // trim(output_path))
            return
        end if
        open(newunit=input_unit, file=template_path, status='old', action='read', iostat=ios)
        if (ios /= 0) then
            close(output_unit, status='delete')
            call set_error(status, message, 'Cannot reopen static DAT template: ' // trim(template_path))
            return
        end if

        load_count = 0
        do
            read(input_unit, '(A)', iostat=ios) line
            if (ios < 0) exit
            if (ios /= 0) then
                close(input_unit)
                close(output_unit, status='delete')
                call set_error(status, message, 'Error copying static DAT template.')
                return
            end if

            pressure_line = .false.
            if (len_trim(line) >= 24) then
                card = adjustl(line(1:8))
                if (trim(card) == 'PLOAD4') then
                    read(line(9:16), *, iostat=ios) sid
                    if (ios /= 0) then
                        close(input_unit)
                        close(output_unit, status='delete')
                        call set_error(status, message, 'Invalid PLOAD4 load-set ID while copying template.')
                        return
                    end if
                    if (sid == load_set_id) then
                        read(line(17:24), *, iostat=ios) element_id
                        if (ios /= 0) then
                            close(input_unit)
                            close(output_unit, status='delete')
                            call set_error(status, message, 'Invalid PLOAD4 EID while copying template.')
                            return
                        end if
                        element_index = find_element_index(elements, element_id)
                        do i = 1, 4
                            if (.not. format_nastran_real(pressure(element_index, i), pressure_fields(i))) then
                                close(input_unit)
                                close(output_unit, status='delete')
                                call set_error(status, message, 'Pressure value cannot fit a Nastran small field.')
                                return
                            end if
                        end do
                        write(output_line, '(A8,I8,I8,4A8)') 'PLOAD4  ', load_set_id, element_id, pressure_fields
                        write(output_unit, '(A)', iostat=ios) trim(output_line)
                        if (ios /= 0) then
                            close(input_unit)
                            close(output_unit, status='delete')
                            call set_error(status, message, 'Error writing updated PLOAD4 card.')
                            return
                        end if
                        load_count = load_count + 1
                        pressure_line = .true.
                    end if
                end if
            end if
            if (pressure_line) cycle
            write(output_unit, '(A)', iostat=ios) trim(line)
            if (ios /= 0) then
                close(input_unit)
                close(output_unit, status='delete')
                call set_error(status, message, 'Error copying static DAT template.')
                return
            end if
        end do
        close(input_unit)
        close(output_unit, iostat=ios)
        if (ios /= 0) then
            call set_error(status, message, 'Error closing updated static DAT.')
            return
        end if
        if (load_count /= size(elements)) then
            call set_error(status, message, 'Updated PLOAD4 count does not match the pressure-target count.')
        end if
    end subroutine write_pressure_loads

    subroutine read_modal_pch(path, grid_ids, elements, mode_count, young_modulus, poisson_ratio, &
        eigenvalues, mode_vectors, modal_stress, modal_strain, status, message, solid_element_ids)
        character(*), intent(in) :: path
        integer, intent(in) :: grid_ids(:), mode_count
        type(pressure_element), intent(in) :: elements(:)
        real(real64), intent(in) :: young_modulus, poisson_ratio
        real(real64), allocatable, intent(out) :: eigenvalues(:), mode_vectors(:,:,:)
        real(real64), allocatable, intent(out) :: modal_stress(:,:,:), modal_strain(:,:,:)
        integer, intent(out) :: status
        character(*), intent(out) :: message
        integer, intent(in), optional :: solid_element_ids(:)

        integer, allocatable :: grid_lookup(:), element_lookup(:)
        logical, allocatable :: grid_found(:,:), stress_found(:,:), mode_found(:), stress_mode_found(:)
        character(256) :: line
        character(8) :: coordinate_system
        character(8) :: solid_grid_marker
        integer :: unit, ios, line_status, mode, element_type, element_id, grid_id
        integer :: equal_position, grid_index, element_index
        integer :: i, continuation_index, maximum_grid_id, maximum_element_id
        integer :: solid_coordinate_system, solid_corner_count, target_element_type, lookup_id, centroid_id
        real(real64) :: eigenvalue, vector_values(3), record_values(16), values(3)
        real(real64) :: shear_modulus, sxx, syy, txy, solid_stress(6)
        logical :: in_stress_section

        status = 0
        message = ''
        if (mode_count < 1 .or. mode_count > 100) then
            call set_error(status, message, 'Modal PCH reader supports between 1 and 100 modes.')
            return
        end if
        if (size(grid_ids) == 0 .or. size(elements) == 0) then
            call set_error(status, message, 'Modal PCH reader requires GRID IDs and CQUAD4 elements.')
            return
        end if
        if (.not. ieee_is_finite(young_modulus) .or. young_modulus <= 0.0_real64 .or. &
            .not. ieee_is_finite(poisson_ratio) .or. poisson_ratio <= -1.0_real64 .or. &
            poisson_ratio >= 0.5_real64) then
            call set_error(status, message, 'Young modulus or Poisson ratio is outside the supported range.')
            return
        end if

        maximum_grid_id = maxval(grid_ids)
        target_element_type = 33
        if (present(solid_element_ids)) then
            if (size(solid_element_ids) /= size(elements)) then
                call set_error(status, message, 'Solid element mapping does not match pressure elements.')
                return
            end if
            target_element_type = 67
            maximum_element_id = maxval(solid_element_ids)
            if (minval(solid_element_ids) <= 0) then
                call set_error(status, message, 'Solid element IDs must be positive.')
                return
            end if
        else
            maximum_element_id = maxval(elements%id)
        end if
        if (minval(grid_ids) <= 0 .or. maximum_grid_id > max_model_records .or. &
            minval(elements%id) <= 0 .or. maximum_element_id > max_model_records) then
            call set_error(status, message, 'GRID and element IDs must be positive and no greater than 250000.')
            return
        end if
        allocate(grid_lookup(maximum_grid_id), element_lookup(maximum_element_id))
        grid_lookup = 0
        element_lookup = 0
        do i = 1, size(grid_ids)
            if (grid_lookup(grid_ids(i)) /= 0) then
                call set_error(status, message, 'Duplicate GRID ID supplied to modal PCH reader.')
                return
            end if
            grid_lookup(grid_ids(i)) = i
        end do
        do i = 1, size(elements)
            lookup_id = elements(i)%id
            if (present(solid_element_ids)) lookup_id = solid_element_ids(i)
            if (element_lookup(lookup_id) /= 0) then
                call set_error(status, message, 'Duplicate target EID supplied to modal PCH reader.')
                return
            end if
            element_lookup(lookup_id) = i
        end do

        allocate(eigenvalues(mode_count), mode_vectors(size(grid_ids), mode_count, 3))
        allocate(modal_stress(size(elements), mode_count, 6), modal_strain(size(elements), mode_count, 6))
        allocate(grid_found(size(grid_ids), mode_count), stress_found(size(elements), mode_count))
        allocate(mode_found(mode_count), stress_mode_found(mode_count))
        eigenvalues = 0.0_real64
        mode_vectors = 0.0_real64
        modal_stress = 0.0_real64
        modal_strain = 0.0_real64
        grid_found = .false.
        stress_found = .false.
        mode_found = .false.
        stress_mode_found = .false.

        open(newunit=unit, file=path, status='old', action='read', iostat=ios)
        if (ios /= 0) then
            call set_error(status, message, 'Cannot open modal PCH file: ' // trim(path))
            return
        end if

        do
            read(unit, '(A)', iostat=ios) line
            if (ios < 0) exit
            if (ios /= 0) then
                close(unit)
                call set_error(status, message, 'Error reading modal eigenvectors: ' // trim(path))
                return
            end if
            if (index(line, '$EIGENVECTOR') == 0) cycle

            do
                read(unit, '(A)', iostat=ios) line
                if (ios /= 0) then
                    close(unit)
                    call set_error(status, message, 'Incomplete modal eigenvector header in PCH.')
                    return
                end if
                if (index(line, '$EIGENVALUE') > 0) exit
                if (index(line, '$TITLE') > 0) then
                    close(unit)
                    call set_error(status, message, 'Modal eigenvector block has no eigenvalue header.')
                    return
                end if
            end do

            call parse_modal_header(line, eigenvalue, mode, line_status)
            if (line_status /= 0) then
                close(unit)
                call set_error(status, message, 'Malformed modal eigenvalue header: ' // trim(line))
                return
            end if
            if (mode < 1 .or. mode > mode_count) cycle
            if (mode_found(mode)) then
                close(unit)
                call set_error(status, message, 'Duplicate eigenvector mode in modal PCH.')
                return
            end if
            mode_found(mode) = .true.
            eigenvalues(mode) = eigenvalue

            do
                read(unit, '(A)', iostat=ios) line
                if (ios < 0) then
                    close(unit)
                    call set_error(status, message, 'Modal PCH ended inside an eigenvector block.')
                    return
                end if
                if (ios /= 0) then
                    close(unit)
                    call set_error(status, message, 'Error reading GRID data in modal eigenvector block.')
                    return
                end if
                if (line(1:1) == '$') then
                    backspace(unit, iostat=ios)
                    if (ios /= 0) then
                        close(unit)
                        call set_error(status, message, 'Could not reposition in modal PCH after eigenvectors.')
                        return
                    end if
                    exit
                end if
                if (len(line) < 72) then
                    close(unit)
                    call set_error(status, message, 'Incomplete GRID data in modal eigenvector block.')
                    return
                end if
                read(line(1:72), '(I10,A8,3E18.6)', iostat=line_status) &
                    grid_id, coordinate_system, vector_values
                if (line_status /= 0) then
                    close(unit)
                    call set_error(status, message, 'Invalid modal eigenvector record: ' // trim(line))
                    return
                end if
                if (trim(adjustl(coordinate_system)) /= 'G') then
                    close(unit)
                    call set_error(status, message, 'Modal eigenvector is not in the basic GRID coordinate system.')
                    return
                end if
                grid_index = 0
                if (grid_id <= maximum_grid_id) grid_index = grid_lookup(grid_id)
                if (grid_index > 0 .and. mode >= 1 .and. mode <= mode_count) then
                    if (grid_found(grid_index, mode)) then
                        close(unit)
                        call set_error(status, message, 'Duplicate GRID ID in modal eigenvector block.')
                        return
                    end if
                    grid_found(grid_index, mode) = .true.
                    mode_vectors(grid_index, mode, :) = vector_values
                end if

                read(unit, '(A)', iostat=ios) line
                if (ios /= 0 .or. index(line, '-CONT-') /= 1) then
                    close(unit)
                    call set_error(status, message, 'Missing rotational continuation in modal eigenvector block.')
                    return
                end if
            end do
        end do
        close(unit)

        if (.not. all(mode_found)) then
            call set_error(status, message, 'Modal PCH does not contain every requested eigenvector mode.')
            return
        end if
        if (.not. all(grid_found)) then
            call set_error(status, message, 'Modal PCH does not contain every requested GRID ID in every mode.')
            return
        end if

        open(newunit=unit, file=path, status='old', action='read', iostat=ios)
        if (ios /= 0) then
            call set_error(status, message, 'Cannot reopen modal PCH file: ' // trim(path))
            return
        end if

        element_type = 0
        mode = 0
        in_stress_section = .false.
        do
            read(unit, '(A)', iostat=ios) line
            if (ios < 0) exit
            if (ios /= 0) then
                close(unit)
                call set_error(status, message, 'Error reading modal stress records: ' // trim(path))
                return
            end if
            if (index(line, '$ELEMENT STRESSES') > 0) then
                element_type = 0
                mode = 0
                in_stress_section = .true.
                cycle
            end if
            if (index(line, '$TITLE') > 0 .or. index(line, '$ELEMENT STRAINS') > 0 .or. &
                index(line, '$EIGENVECTOR') > 0) then
                element_type = 0
                mode = 0
                in_stress_section = .false.
                cycle
            end if
            if (.not. in_stress_section) cycle
            if (index(line, '$ELEMENT TYPE') > 0) then
                equal_position = index(line, '=')
                if (equal_position == 0) then
                    close(unit)
                    call set_error(status, message, 'Malformed PCH element-type header: ' // trim(line))
                    return
                end if
                read(line(equal_position + 1:), *, iostat=line_status) element_type
                if (line_status /= 0) then
                    close(unit)
                    call set_error(status, message, 'Invalid PCH element-type header: ' // trim(line))
                    return
                end if
                mode = 0
                cycle
            end if
            if (index(line, '$EIGENVALUE') > 0) then
                call parse_modal_header(line, eigenvalue, mode, line_status)
                if (line_status /= 0) then
                    close(unit)
                    call set_error(status, message, 'Malformed modal stress eigenvalue header: ' // trim(line))
                    return
                end if
                if (element_type == target_element_type .and. mode >= 1 .and. mode <= mode_count) then
                    if (abs(eigenvalue - eigenvalues(mode)) > &
                        1.0e-6_real64 * max(1.0_real64, abs(eigenvalues(mode)))) then
                        close(unit)
                        call set_error(status, message, 'Modal stress eigenvalue does not match eigenvector data.')
                        return
                    end if
                    if (stress_mode_found(mode)) then
                        close(unit)
                        call set_error(status, message, 'Duplicate target stress block for a modal mode.')
                        return
                    end if
                    stress_mode_found(mode) = .true.
                end if
                cycle
            end if
            if (element_type /= target_element_type .or. mode < 1 .or. mode > mode_count) cycle

            read(line(1:10), '(I10)', iostat=line_status) element_id
            if (line_status /= 0) cycle
            if (target_element_type == 67) then
                read(line(1:72), *, iostat=line_status) element_id, solid_coordinate_system, &
                    solid_grid_marker, solid_corner_count
                if (line_status /= 0 .or. solid_coordinate_system /= 0 .or. &
                    trim(solid_grid_marker) /= 'GRID' .or. solid_corner_count /= 8) then
                    close(unit)
                    call set_error(status, message, 'Unsupported CHEXA stress record or coordinate system: ' // trim(line))
                    return
                end if
                solid_stress = 0.0_real64
                do continuation_index = 1, 63
                    read(unit, '(A)', iostat=ios) line
                    if (ios /= 0 .or. index(line, '-CONT-') /= 1 .or. len_trim(line) < 72) then
                        close(unit)
                        call set_error(status, message, 'Incomplete CHEXA stress continuation in modal PCH.')
                        return
                    end if
                    select case (continuation_index)
                    case (1)
                        read(line(19:36), '(I18)', iostat=line_status) centroid_id
                        if (line_status /= 0 .or. centroid_id /= 0) then
                            close(unit)
                            call set_error(status, message, 'CHEXA stress record does not start with the centroid.')
                            return
                        end if
                        read(line(37:72), '(2E18.6)', iostat=line_status) solid_stress(1:2)
                    case (4)
                        read(line(19:54), '(2E18.6)', iostat=line_status) solid_stress(3:4)
                    case (6)
                        read(line(19:54), '(2E18.6)', iostat=line_status) solid_stress(5:6)
                    end select
                    if (line_status /= 0) then
                        close(unit)
                        call set_error(status, message, 'Invalid CHEXA centroid stress in modal PCH.')
                        return
                    end if
                end do
                element_index = 0
                if (element_id > 0 .and. element_id <= maximum_element_id) element_index = element_lookup(element_id)
                if (element_index == 0) cycle
                if (stress_found(element_index, mode)) then
                    close(unit)
                    call set_error(status, message, 'Duplicate CHEXA EID in modal stress block.')
                    return
                end if
                stress_found(element_index, mode) = .true.
                modal_stress(element_index, mode, :) = solid_stress
                shear_modulus = young_modulus / (2.0_real64 * (1.0_real64 + poisson_ratio))
                modal_strain(element_index, mode, 1) = &
                    (solid_stress(1) - poisson_ratio * (solid_stress(3) + solid_stress(5))) / young_modulus
                modal_strain(element_index, mode, 3) = &
                    (solid_stress(3) - poisson_ratio * (solid_stress(1) + solid_stress(5))) / young_modulus
                modal_strain(element_index, mode, 5) = &
                    (solid_stress(5) - poisson_ratio * (solid_stress(1) + solid_stress(3))) / young_modulus
                modal_strain(element_index, mode, 2) = solid_stress(2) / shear_modulus
                modal_strain(element_index, mode, 4) = solid_stress(4) / shear_modulus
                modal_strain(element_index, mode, 6) = solid_stress(6) / shear_modulus
                cycle
            end if
            if (len(line) < 72) then
                close(unit)
                call set_error(status, message, 'Truncated CQUAD4 stress record in modal PCH.')
                return
            end if
            read(line(11:72), *, iostat=line_status) record_values(1:3)
            if (line_status /= 0) then
                close(unit)
                call set_error(status, message, 'Invalid CQUAD4 stress record: ' // trim(line))
                return
            end if
            do continuation_index = 1, 4
                read(unit, '(A)', iostat=ios) line
                if (ios /= 0 .or. index(line, '-CONT-') /= 1 .or. len(line) < 72) then
                    close(unit)
                    call set_error(status, message, 'Incomplete CQUAD4 stress continuation in modal PCH.')
                    return
                end if
                read(line(9:72), *, iostat=line_status) values
                if (line_status /= 0) then
                    close(unit)
                    call set_error(status, message, 'Invalid CQUAD4 stress continuation: ' // trim(line))
                    return
                end if
                record_values(continuation_index * 3 + 1:continuation_index * 3 + 3) = values
            end do
            read(unit, '(A)', iostat=ios) line
            if (ios /= 0 .or. index(line, '-CONT-') /= 1 .or. len(line) < 72) then
                close(unit)
                call set_error(status, message, 'Missing final CQUAD4 stress continuation in modal PCH.')
                return
            end if
            read(line(9:72), *, iostat=line_status) record_values(16)
            if (line_status /= 0) then
                close(unit)
                call set_error(status, message, 'Invalid final CQUAD4 stress continuation: ' // trim(line))
                return
            end if

            element_index = 0
            if (element_id <= maximum_element_id) element_index = element_lookup(element_id)
            if (element_index == 0) cycle
            if (stress_found(element_index, mode)) then
                close(unit)
                call set_error(status, message, 'Duplicate CQUAD4 EID in modal stress block.')
                return
            end if
            stress_found(element_index, mode) = .true.

            sxx = 0.5_real64 * (record_values(2) + record_values(10))
            syy = 0.5_real64 * (record_values(3) + record_values(11))
            txy = 0.5_real64 * (record_values(4) + record_values(12))
            modal_stress(element_index, mode, 1) = sxx
            modal_stress(element_index, mode, 2) = txy
            modal_stress(element_index, mode, 3) = syy
            shear_modulus = young_modulus / (2.0_real64 * (1.0_real64 + poisson_ratio))
            modal_strain(element_index, mode, 1) = (sxx - poisson_ratio * syy) / young_modulus
            modal_strain(element_index, mode, 2) = txy / shear_modulus
            modal_strain(element_index, mode, 3) = (syy - poisson_ratio * sxx) / young_modulus
        end do
        close(unit)

        if (.not. all(stress_mode_found)) then
            call set_error(status, message, 'Modal PCH does not contain every requested target stress block.')
            return
        end if
        if (.not. all(stress_found)) then
            call set_error(status, message, 'Modal PCH is missing a target element stress result.')
            return
        end if
        if (.not. all(ieee_is_finite(eigenvalues)) .or. .not. all(ieee_is_finite(mode_vectors)) .or. &
            .not. all(ieee_is_finite(modal_stress)) .or. .not. all(ieee_is_finite(modal_strain))) then
            call set_error(status, message, 'Modal PCH contains a non-finite result.')
        end if
    end subroutine read_modal_pch

    subroutine parse_modal_header(line, eigenvalue, mode, ios)
        character(*), intent(in) :: line
        real(real64), intent(out) :: eigenvalue
        integer, intent(out) :: mode, ios
        integer :: equal_position, mode_position

        eigenvalue = 0.0_real64
        mode = 0
        equal_position = index(line, '=')
        mode_position = index(line, 'MODE =')
        if (equal_position == 0 .or. mode_position == 0) then
            ios = 1
            return
        end if
        read(line(equal_position + 1:), *, iostat=ios) eigenvalue
        if (ios /= 0) return
        read(line(mode_position + 6:), *, iostat=ios) mode
    end subroutine parse_modal_header

    subroutine parse_node_id(field, value, ios)
        character(*), intent(in) :: field
        integer, intent(out) :: value, ios
        character(64) :: token

        token = adjustl(field)
        if (len_trim(token) == 0) then
            ios = 1
            value = 0
            return
        end if
        read(token, *, iostat=ios) value
    end subroutine parse_node_id

    logical function format_nastran_real(value, field)
        real(real64), intent(in) :: value
        character(8), intent(out) :: field

        character(32) :: mantissa_text
        character(16) :: exponent_text, format_spec
        character(1) :: sign_text
        real(real64) :: mantissa, rounded_mantissa
        integer :: exponent, available, decimal_places, ios, attempt, field_length

        format_nastran_real = .false.
        field = ' '
        if (.not. ieee_is_finite(value)) return
        if (abs(value) < tiny(1.0_real64)) then
            field = '      0.'
            format_nastran_real = .true.
            return
        end if

        sign_text = ' '
        if (value < 0.0_real64) sign_text = '-'
        exponent = floor(log10(abs(value)))
        mantissa = abs(value) / (10.0_real64 ** exponent)

        do attempt = 1, 2
            if (exponent >= 0) then
                write(exponent_text, '("+",I0)') exponent
            else
                write(exponent_text, '(I0)') exponent
            end if
            available = 8 - len_trim(exponent_text)
            if (sign_text == '-') available = available - 1
            decimal_places = available - 2
            if (decimal_places < 0) return

            write(format_spec, '("(F24.",I0,")")') decimal_places
            write(mantissa_text, format_spec) mantissa
            mantissa_text = trim(adjustl(mantissa_text))
            read(mantissa_text, *, iostat=ios) rounded_mantissa
            if (ios /= 0) return
            if (rounded_mantissa >= 10.0_real64) then
                exponent = exponent + 1
                mantissa = 1.0_real64
                cycle
            end if

            if (sign_text == '-') then
                mantissa_text = '-' // trim(mantissa_text)
            end if
            field_length = len_trim(mantissa_text) + len_trim(exponent_text)
            if (field_length > len(field)) return
            field(len(field) - field_length + 1:) = trim(mantissa_text) // trim(exponent_text)
            format_nastran_real = .true.
            return
        end do
    end function format_nastran_real

    subroutine solve_complex_system(matrix, rhs, solution, status, message)
        complex(real64), intent(in) :: matrix(:,:), rhs(:)
        complex(real64), intent(out) :: solution(:)
        integer, intent(out) :: status
        character(*), intent(out) :: message

        complex(real64), allocatable :: work_matrix(:,:), work_rhs(:), row_buffer(:)
        complex(real64) :: factor, value_buffer
        real(real64) :: pivot_magnitude, pivot_tolerance, matrix_scale
        integer :: n, column, row, pivot

        status = 0
        message = ''
        n = size(rhs)
        if (n == 0 .or. size(matrix, 1) /= n .or. size(matrix, 2) /= n .or. size(solution) /= n) then
            call set_error(status, message, 'Complex linear-system dimensions do not match.')
            return
        end if
        if (.not. all(ieee_is_finite(real(matrix, kind=real64))) .or. &
            .not. all(ieee_is_finite(aimag(matrix))) .or. &
            .not. all(ieee_is_finite(real(rhs, kind=real64))) .or. &
            .not. all(ieee_is_finite(aimag(rhs)))) then
            call set_error(status, message, 'Complex linear system contains a non-finite value.')
            return
        end if

        allocate(work_matrix(n,n), work_rhs(n), row_buffer(n))
        work_matrix = matrix
        work_rhs = rhs
        matrix_scale = maxval(abs(work_matrix))
        pivot_tolerance = 100.0_real64 * epsilon(1.0_real64) * max(1.0_real64, matrix_scale) * real(n, real64)

        do column = 1, n
            pivot = column - 1 + maxloc(abs(work_matrix(column:n, column)), dim=1)
            pivot_magnitude = abs(work_matrix(pivot, column))
            if (pivot_magnitude <= pivot_tolerance) then
                call set_error(status, message, 'Complex linear system is singular or ill-conditioned.')
                return
            end if
            if (pivot /= column) then
                row_buffer = work_matrix(column, :)
                work_matrix(column, :) = work_matrix(pivot, :)
                work_matrix(pivot, :) = row_buffer
                value_buffer = work_rhs(column)
                work_rhs(column) = work_rhs(pivot)
                work_rhs(pivot) = value_buffer
            end if

            do row = column + 1, n
                factor = work_matrix(row, column) / work_matrix(column, column)
                work_matrix(row, column:n) = work_matrix(row, column:n) - &
                    factor * work_matrix(column, column:n)
                work_rhs(row) = work_rhs(row) - factor * work_rhs(column)
            end do
        end do

        solution(n) = work_rhs(n) / work_matrix(n, n)
        do row = n - 1, 1, -1
            solution(row) = (work_rhs(row) - &
                sum(work_matrix(row, row+1:n) * solution(row+1:n))) / work_matrix(row, row)
        end do
        if (.not. all(ieee_is_finite(real(solution, kind=real64))) .or. &
            .not. all(ieee_is_finite(aimag(solution)))) then
            call set_error(status, message, 'Complex linear solver produced a non-finite value.')
        end if
    end subroutine solve_complex_system

    integer function find_grid_index(grid_ids, node_id) result(grid_index)
        integer, intent(in) :: grid_ids(:), node_id
        integer :: i

        grid_index = 0
        do i = 1, size(grid_ids)
            if (grid_ids(i) == node_id) then
                grid_index = i
                return
            end if
        end do
    end function find_grid_index

    integer function find_element_index(elements, element_id) result(element_index)
        type(pressure_element), intent(in) :: elements(:)
        integer, intent(in) :: element_id
        integer :: i

        element_index = 0
        do i = 1, size(elements)
            if (elements(i)%id == element_id) then
                element_index = i
                return
            end if
        end do
    end function find_element_index

    logical function valid_component_set(component_set)
        character(*), intent(in) :: component_set
        integer :: i

        valid_component_set = len_trim(component_set) > 0
        do i = 1, len_trim(component_set)
            if (component_set(i:i) < '1' .or. component_set(i:i) > '6') then
                valid_component_set = .false.
                return
            end if
        end do
    end function valid_component_set

    logical function contains_node(nodes, count, node_id)
        integer, intent(in) :: nodes(:), count, node_id
        integer :: i

        contains_node = .false.
        do i = 1, count
            if (nodes(i) == node_id) then
                contains_node = .true.
                return
            end if
        end do
    end function contains_node

    subroutine set_error(status, message, text)
        integer, intent(out) :: status
        character(*), intent(out) :: message
        character(*), intent(in) :: text

        status = 1
        message = text
    end subroutine set_error

    function integer_text(value) result(text)
        integer, intent(in) :: value
        character(32) :: text

        write(text, '(I0)') value
        text = trim(adjustl(text))
    end function integer_text

end module pressure_optimization
