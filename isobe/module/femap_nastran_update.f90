module femap_nastran_update
    use iso_fortran_env, only: real64, error_unit
    implicit none
    private

    public :: node_record
    public :: read_grid_model
    public :: read_pch_frequency
    public :: read_pch_static_displacements
    public :: write_coordinate_updates
    public :: parse_nastran_real
    public :: fail

    type :: node_record
        integer :: id
        real(real64) :: xyz(3)
        real(real64) :: displacement(3) = 0.0_real64
        logical :: displacement_found = .false.
    end type node_record

contains

    subroutine read_grid_model(path, nodes)
        character(*), intent(in) :: path
        type(node_record), allocatable, intent(out) :: nodes(:)
        character(512) :: line
        character(8) :: card
        integer :: unit, ios, grid_count, i, j, node_id, coordinate_system_id
        logical :: enddata_found

        open(newunit=unit, file=path, status='old', action='read', iostat=ios)
        if (ios /= 0) call fail('Cannot open DAT file: ' // trim(path))

        grid_count = 0
        enddata_found = .false.
        do
            read(unit, '(A)', iostat=ios) line
            if (ios < 0) exit
            if (ios /= 0) call fail('Error while scanning DAT file: ' // trim(path))

            if (index(adjustl(line), 'ENDDATA') == 1) then
                enddata_found = .true.
                exit
            end if

            card = adjustl(line(1:8))
            if (trim(card) == 'GRID') then
                grid_count = grid_count + 1
            else if (trim(card) == 'GRID*' .or. index(line, 'GRID,') == 1) then
                call fail('Only fixed-field small GRID cards are supported: ' // trim(line))
            end if
        end do
        close(unit)

        if (.not. enddata_found) call fail('DAT file has no ENDDATA card: ' // trim(path))
        if (grid_count == 0) call fail('DAT file contains no GRID cards: ' // trim(path))

        allocate(nodes(grid_count))
        do i = 1, grid_count
            nodes(i)%id = 0
            nodes(i)%xyz = 0.0_real64
            nodes(i)%displacement = 0.0_real64
            nodes(i)%displacement_found = .false.
        end do
        open(newunit=unit, file=path, status='old', action='read', iostat=ios)
        if (ios /= 0) call fail('Cannot reopen DAT file: ' // trim(path))

        i = 0
        do
            read(unit, '(A)', iostat=ios) line
            if (ios < 0) exit
            if (ios /= 0) call fail('Error while reading GRID cards: ' // trim(path))
            if (index(adjustl(line), 'ENDDATA') == 1) exit

            card = adjustl(line(1:8))
            if (trim(card) /= 'GRID') cycle

            if (len_trim(line) < 48) call fail('Incomplete GRID card: ' // trim(line))
            read(line(9:16), '(I8)', iostat=ios) node_id
            if (ios /= 0) call fail('Invalid GRID ID: ' // trim(line))
            coordinate_system_id = 0
            if (len_trim(line(17:24)) > 0) then
                read(line(17:24), '(I8)', iostat=ios) coordinate_system_id
                if (ios /= 0) call fail('Invalid GRID coordinate system ID: ' // trim(line))
            end if
            if (coordinate_system_id /= 0) then
                call fail('Only GRID coordinates in the basic coordinate system (CP=0) are supported.')
            end if

            i = i + 1
            if (i > grid_count) call fail('GRID count changed while reading DAT.')
            do j = 1, i - 1
                if (nodes(j)%id == node_id) call fail('Duplicate GRID ID in DAT.')
            end do
            nodes(i)%id = node_id
            nodes(i)%xyz(1) = parse_nastran_real(line(25:32), ios)
            if (ios /= 0) call fail('Invalid GRID X1 field: ' // trim(line))
            nodes(i)%xyz(2) = parse_nastran_real(line(33:40), ios)
            if (ios /= 0) call fail('Invalid GRID X2 field: ' // trim(line))
            nodes(i)%xyz(3) = parse_nastran_real(line(41:48), ios)
            if (ios /= 0) call fail('Invalid GRID X3 field: ' // trim(line))
        end do
        close(unit)

        if (i /= grid_count) call fail('The GRID count changed while reading DAT.')
    end subroutine read_grid_model

    subroutine read_pch_frequency(path, target_frequency, nodes)
        character(*), intent(in) :: path
        real(real64), intent(in) :: target_frequency
        type(node_record), intent(inout) :: nodes(:)
        character(512) :: line
        character(8) :: coordinate_system
        integer :: unit, ios, i, node_id, node_index, equal_position
        integer :: selected_blocks
        real(real64) :: frequency, magnitude(3), phase(3), ignored(3)
        real(real64), parameter :: pi = acos(-1.0_real64)
        real(real64) :: tolerance
        logical :: in_displacements, magnitude_phase

        open(newunit=unit, file=path, status='old', action='read', iostat=ios)
        if (ios /= 0) call fail('Cannot open PCH file: ' // trim(path))

        in_displacements = .false.
        magnitude_phase = .false.
        selected_blocks = 0
        tolerance = max(1.0e-6_real64, abs(target_frequency) * 1.0e-8_real64)

        do
            read(unit, '(A)', iostat=ios) line
            if (ios < 0) exit
            if (ios /= 0) call fail('Error while reading PCH file: ' // trim(path))

            if (index(line, '$TITLE') > 0) then
                in_displacements = .false.
                magnitude_phase = .false.
            else if (index(line, '$DISPLACEMENTS') > 0) then
                in_displacements = .true.
                magnitude_phase = .false.
            else if (index(line, '$MAGNITUDE-PHASE OUTPUT') > 0 .and. in_displacements) then
                magnitude_phase = .true.
            else if (index(line, '$FREQUENCY') > 0 .and. in_displacements .and. magnitude_phase) then
                equal_position = index(line, '=')
                if (equal_position == 0) call fail('Malformed PCH frequency header: ' // trim(line))
                read(line(equal_position + 1:), *, iostat=ios) frequency
                if (ios /= 0) call fail('Invalid PCH frequency header: ' // trim(line))

                if (abs(frequency - target_frequency) <= tolerance) then
                    selected_blocks = selected_blocks + 1
                    if (selected_blocks > 1) then
                        call fail('More than one displacement block matches the requested frequency.')
                    end if
                end if

                do i = 1, size(nodes)
                    read(unit, '(A)', iostat=ios) line
                    if (ios /= 0) call fail('Missing PCH displacement record.')
                    read(line, '(I10,A8,3ES18.6E2)', iostat=ios) node_id, coordinate_system, magnitude
                    if (ios /= 0) call fail('Invalid PCH displacement magnitude record: ' // trim(line))

                    read(unit, '(A)', iostat=ios) line
                    if (ios /= 0) call fail('Missing PCH rotational magnitude continuation.')
                    read(line, '(18X,3ES18.6E2)', iostat=ios) ignored
                    if (ios /= 0) call fail('Invalid PCH rotational magnitude continuation.')

                    read(unit, '(A)', iostat=ios) line
                    if (ios /= 0) call fail('Missing PCH displacement phase continuation.')
                    read(line, '(18X,3ES18.6E2)', iostat=ios) phase
                    if (ios /= 0) call fail('Invalid PCH displacement phase continuation.')

                    read(unit, '(A)', iostat=ios) line
                    if (ios /= 0) call fail('Missing PCH rotational phase continuation.')
                    read(line, '(18X,3ES18.6E2)', iostat=ios) ignored
                    if (ios /= 0) call fail('Invalid PCH rotational phase continuation.')

                    if (abs(frequency - target_frequency) > tolerance) cycle
                    if (trim(adjustl(coordinate_system)) /= 'G') then
                        call fail('Selected PCH displacement is not in the basic GRID coordinate system.')
                    end if

                    node_index = find_node(nodes, node_id)
                    if (node_index == 0) then
                        call fail('PCH GRID ID is not present in the input DAT: ' // integer_text(node_id))
                    end if
                    if (nodes(node_index)%displacement_found) then
                        call fail('Duplicate GRID ID in selected PCH frequency block.')
                    end if

                    nodes(node_index)%displacement = magnitude * &
                        cos(phase * pi / 180.0_real64)
                    nodes(node_index)%displacement_found = .true.
                end do
            end if
        end do
        close(unit)

        if (selected_blocks == 0) then
            call fail('Requested frequency was not found in the PCH displacement output.')
        end if
        if (.not. all(nodes%displacement_found)) then
            call fail('Selected PCH block does not contain every GRID ID from the DAT.')
        end if
    end subroutine read_pch_frequency

    subroutine read_pch_static_displacements(path, nodes)
        character(*), intent(in) :: path
        type(node_record), intent(inout) :: nodes(:)
        character(256) :: line
        character(8) :: coordinate_system
        integer :: unit, ios, node_id, node_index, i
        real(real64) :: displacement(3)
        logical :: block_found

        do i = 1, size(nodes)
            nodes(i)%displacement = 0.0_real64
            nodes(i)%displacement_found = .false.
        end do
        open(newunit=unit, file=path, status='old', action='read', iostat=ios)
        if (ios /= 0) call fail('Cannot open static PCH file: ' // trim(path))

        block_found = .false.
        do
            read(unit, '(A)', iostat=ios) line
            if (ios < 0) exit
            if (ios /= 0) call fail('Error reading static PCH file: ' // trim(path))
            if (index(line, '$DISPLACEMENTS') == 0) cycle

            block_found = .true.
            do
                read(unit, '(A)', iostat=ios) line
                if (ios /= 0) call fail('Incomplete static displacement header in PCH.')
                if (index(line, '$REAL OUTPUT') > 0) exit
                if (index(line, '$TITLE') > 0) call fail('Static displacement block has no real output header.')
            end do
            do
                read(unit, '(A)', iostat=ios) line
                if (ios /= 0) call fail('Incomplete static displacement subcase header in PCH.')
                if (index(line, '$SUBCASE ID') > 0) exit
                if (index(line, '$TITLE') > 0) call fail('Static displacement block has no subcase header.')
            end do

            do
                read(unit, '(A)', iostat=ios) line
                if (ios < 0) exit
                if (ios /= 0) call fail('Error reading static displacement records.')
                if (line(1:1) == '$') then
                    backspace(unit, iostat=ios)
                    if (ios /= 0) call fail('Could not reposition in static PCH after displacement records.')
                    exit
                end if
                if (len(line) < 72) call fail('Truncated static displacement record: ' // trim(line))
                read(line(1:72), '(I10,A8,3E18.6)', iostat=ios) node_id, coordinate_system, displacement
                if (ios /= 0) call fail('Invalid static displacement record: ' // trim(line))
                if (trim(adjustl(coordinate_system)) /= 'G') then
                    call fail('Static displacement is not in the basic GRID coordinate system.')
                end if
                node_index = find_node(nodes, node_id)
                if (node_index == 0) then
                    call fail('Static PCH GRID ID is not present in the input DAT: ' // integer_text(node_id))
                end if
                if (nodes(node_index)%displacement_found) then
                    call fail('Duplicate GRID ID in static displacement block.')
                end if
                nodes(node_index)%displacement = displacement
                nodes(node_index)%displacement_found = .true.

                read(unit, '(A)', iostat=ios) line
                if (ios /= 0 .or. index(line, '-CONT-') /= 1) then
                    call fail('Missing rotational continuation in static displacement block.')
                end if
            end do
            exit
        end do
        close(unit)

        if (.not. block_found) call fail('Static PCH contains no displacement output.')
        if (.not. all(nodes%displacement_found)) then
            call fail('Static PCH does not contain every GRID ID from the DAT.')
        end if
    end subroutine read_pch_static_displacements

    subroutine write_coordinate_updates(path, nodes, update_scale)
        character(*), intent(in) :: path
        type(node_record), intent(in) :: nodes(:)
        real(real64), intent(in) :: update_scale
        integer :: unit, ios, i
        real(real64) :: updated_xyz(3)

        open(newunit=unit, file=path, status='new', action='write', iostat=ios)
        if (ios /= 0) call fail('Cannot create coordinate update file: ' // trim(path))

        do i = 1, size(nodes)
            updated_xyz = nodes(i)%xyz + update_scale * nodes(i)%displacement
            write(unit, '(I0,",",ES24.16E3,",",ES24.16E3,",",ES24.16E3)', iostat=ios) &
                nodes(i)%id, updated_xyz
            if (ios /= 0) call fail('Error writing coordinate update file: ' // trim(path))
        end do
        close(unit, iostat=ios)
        if (ios /= 0) call fail('Error closing coordinate update file: ' // trim(path))
    end subroutine write_coordinate_updates

    integer function find_node(nodes, node_id) result(node_index)
        type(node_record), intent(in) :: nodes(:)
        integer, intent(in) :: node_id
        integer :: i

        node_index = 0
        do i = 1, size(nodes)
            if (nodes(i)%id == node_id) then
                node_index = i
                return
            end if
        end do
    end function find_node

    real(real64) function parse_nastran_real(field, ios) result(value)
        character(*), intent(in) :: field
        integer, intent(out) :: ios
        character(64) :: token, normalized
        integer :: i, token_length

        token = trim(adjustl(field))
        token_length = len_trim(token)
        if (token_length == 0) then
            value = 0.0_real64
            ios = 0
            return
        end if

        do i = 1, token_length
            if (token(i:i) == 'd' .or. token(i:i) == 'D') token(i:i) = 'E'
        end do

        if (index(token, 'E') == 0 .and. index(token, 'e') == 0) then
            do i = 2, token_length
                if (token(i:i) == '+' .or. token(i:i) == '-') then
                    token = token(:i-1) // 'E' // token(i:)
                    exit
                end if
            end do
        end if

        normalized = trim(token)
        read(normalized, *, iostat=ios) value
    end function parse_nastran_real

    function integer_text(value) result(text)
        integer, intent(in) :: value
        character(32) :: text

        write(text, '(I0)') value
        text = trim(adjustl(text))
    end function integer_text

    subroutine fail(message)
        character(*), intent(in) :: message

        write(error_unit, '(A)') 'ERROR: ' // trim(message)
        error stop 1
    end subroutine fail

end module femap_nastran_update