module disk_geometry
    use iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use femap_nastran_update, only: node_record, fail
    use pressure_optimization, only: pressure_element
    implicit none
    private
    public :: hex_element, read_disk_hexes, validate_disk_faces, disk_volume, compare_disk_nodes, compare_disk_hexes

    type :: hex_element
        integer :: id
        integer :: nodes(8)
    end type

    real(real64), parameter :: signs(3,8) = reshape([ &
        -1d0,-1d0,-1d0, 1d0,-1d0,-1d0, 1d0,1d0,-1d0, -1d0,1d0,-1d0, &
        -1d0,-1d0,1d0, 1d0,-1d0,1d0, 1d0,1d0,1d0, -1d0,1d0,1d0 ], [3,8])
contains
    subroutine read_disk_hexes(path, hexes)
        character(*), intent(in) :: path
        type(hex_element), allocatable, intent(out) :: hexes(:)
        type(hex_element), allocatable :: buffer(:)
        integer :: u, ios, count, j, property_id
        character(512) :: line, next
        allocate(buffer(2604))
        count = 0
        open(newunit=u, file=path, status='old', action='read', iostat=ios)
        if (ios /= 0) call fail('Cannot open CHEXA model: ' // trim(path))
        do
            read(u,'(A)',iostat=ios) line
            if (ios < 0) exit
            if (ios /= 0) call fail('Cannot read CHEXA model.')
            if (trim(adjustl(line(1:8))) /= 'CHEXA') cycle
            count = count + 1
            if (count > size(buffer)) call fail('Disk model has more than 2604 CHEXA elements.')
            read(line(9:24),'(2I8)',iostat=ios) buffer(count)%id, property_id
            if (ios /= 0 .or. buffer(count)%id <= 0 .or. property_id /= 1) &
                call fail('Invalid CHEXA ID or unexpected property.')
            do j=1,6
                read(line(25+(j-1)*8:32+(j-1)*8),'(I8)',iostat=ios) buffer(count)%nodes(j)
                if (ios /= 0 .or. buffer(count)%nodes(j) <= 0) call fail('Invalid CHEXA connectivity.')
            end do
            read(u,'(A)',iostat=ios) next
            if (ios /= 0 .or. next(1:1) /= '+') call fail('Missing CHEXA continuation.')
            read(next(9:24),'(2I8)',iostat=ios) buffer(count)%nodes(7:8)
            if (ios /= 0 .or. any(buffer(count)%nodes <= 0) .or. len_trim(next(25:72)) /= 0) &
                call fail('Invalid or non-linear CHEXA continuation.')
        end do
        close(u)
        if (count /= size(buffer)) call fail('Disk model must have exactly 2604 CHEXA elements.')
        do j=1,count
            if (count_id(buffer, buffer(j)%id) /= 1) call fail('Duplicate CHEXA element ID.')
        end do
        allocate(hexes(count))
        hexes = buffer
    end subroutine read_disk_hexes

    integer function count_id(hexes, id) result(n)
        type(hex_element), intent(in) :: hexes(:)
        integer, intent(in) :: id
        n=count(hexes%id == id)
    end function count_id

    subroutine validate_disk_faces(path, faces, solid_ids, hexes)
        character(*), intent(in) :: path
        type(pressure_element), intent(in) :: faces(:)
        integer, intent(in) :: solid_ids(:)
        type(hex_element), intent(in) :: hexes(:)
        logical :: seen(size(faces))
        integer :: u, ios, eid, n(4), i, j, k, f, h, face_number
        integer, parameter :: hex_faces(4,6)=reshape([ &
            1,2,3,4, 5,6,7,8, 1,2,6,5, 2,3,7,6, 3,4,8,7, 4,1,5,8 ],[4,6])
        logical :: valid_face
        character(512) :: line
        if (size(faces) /= 1302 .or. size(solid_ids) /= size(faces)) call fail('Invalid disk face mapping size.')
        do i=1,size(faces)
            if (faces(i)%id <= 0 .or. solid_ids(i) <= 0 .or. any(faces(i)%node_ids <= 0)) &
                call fail('Invalid disk face mapping IDs.')
            if (count(faces%id == faces(i)%id) /= 1 .or. count(solid_ids == solid_ids(i)) /= 1) &
                call fail('Duplicate disk face or solid ID in mapping.')
            h=findloc(hexes%id,solid_ids(i),dim=1)
            if (h == 0) call fail('Mapped CHEXA is missing.')
            do j=1,4
                if (.not. any(hexes(h)%nodes == faces(i)%node_ids(j))) &
                    call fail('Mapped face GRID is not in its CHEXA.')
                if (count(faces(i)%node_ids == faces(i)%node_ids(j)) /= 1) &
                    call fail('Mapped CQUAD4 has duplicate GRID IDs.')
            end do
            valid_face=.false.
            do face_number=1,6
                if (all([(any(hexes(h)%nodes(hex_faces(:,face_number)) == faces(i)%node_ids(j)),j=1,4)])) &
                    valid_face=.true.
            end do
            if (.not. valid_face) call fail('Mapped CQUAD4 is not a CHEXA face.')
        end do
        seen=.false.
        open(newunit=u,file=path,status='old',action='read',iostat=ios)
        if (ios /= 0) call fail('Cannot open static model for face validation.')
        do
            read(u,'(A)',iostat=ios) line
            if (ios < 0) exit
            if (ios /= 0) call fail('Cannot read static CQUAD4 cards.')
            if (trim(adjustl(line(1:8))) /= 'CQUAD4') cycle
            read(line(9:16),'(I8)',iostat=ios) eid
            if (ios /= 0) call fail('Invalid CQUAD4 ID.')
            do k=1,4
                read(line(25+(k-1)*8:32+(k-1)*8),'(I8)',iostat=ios) n(k)
                if (ios /= 0) call fail('Invalid CQUAD4 GRID.')
            end do
            f=findloc(faces%id,eid,dim=1)
            if (f == 0) call fail('Unexpected CQUAD4 in static model.')
            if (seen(f) .or. any(faces(f)%node_ids /= n)) call fail('CQUAD4 mapping or ordering differs.')
            seen(f)=.true.
        end do
        close(u)
        if (.not. all(seen)) call fail('Static model is missing a mapped CQUAD4.')
    end subroutine validate_disk_faces

    subroutine compare_disk_nodes(a, b)
        type(node_record), intent(in) :: a(:), b(:)
        integer :: i, j
        if (size(a) /= 4107 .or. size(b) /= size(a)) call fail('Disk model GRID counts differ.')
        do i=1,size(a)
            j=findloc(b%id,a(i)%id,dim=1)
            if (j == 0) call fail('Disk model GRID IDs differ.')
            if (.not. all(ieee_is_finite(a(i)%xyz)) .or. .not. all(ieee_is_finite(b(j)%xyz))) &
                call fail('Disk model GRID has non-finite coordinates.')
            if (any(abs(a(i)%xyz-b(j)%xyz) > 1.0e-9_real64)) call fail('Disk model GRID coordinates differ.')
        end do
    end subroutine compare_disk_nodes

    subroutine compare_disk_hexes(a, b)
        type(hex_element), intent(in) :: a(:), b(:)
        integer :: i, j
        if (size(a) /= size(b)) call fail('Disk CHEXA counts differ.')
        do i=1,size(a)
            j=findloc(b%id,a(i)%id,dim=1)
            if (j == 0) call fail('Disk CHEXA IDs differ.')
            if (any(a(i)%nodes /= b(j)%nodes)) call fail('Disk CHEXA connectivity differs.')
        end do
    end subroutine compare_disk_hexes

    subroutine disk_volume(nodes, hexes, volume)
        type(node_record), intent(in) :: nodes(:)
        type(hex_element), intent(in) :: hexes(:)
        real(real64), intent(out) :: volume
        integer, allocatable :: lookup(:)
        integer :: i,j,k,idx,sample
        real(real64) :: p(3,8), xi(3), det, a, min_det
        if (size(nodes) /= 4107 .or. size(hexes) /= 2604) call fail('Unexpected disk mesh size.')
        if (minval(nodes%id) <= 0 .or. maxval(nodes%id) > 250000) call fail('Unsupported GRID ID.')
        allocate(lookup(maxval(nodes%id)))
        lookup=0
        do i=1,size(nodes)
            if (lookup(nodes(i)%id) /= 0) call fail('Duplicate GRID ID.')
            lookup(nodes(i)%id)=i
        end do
        volume=0.0_real64
        min_det=huge(1.0_real64)
        a=1.0_real64/sqrt(3.0_real64)
        do i=1,size(hexes)
            do j=1,8
                k=hexes(i)%nodes(j)
                if (k <= 0 .or. k > size(lookup)) call fail('Invalid CHEXA GRID ID.')
                idx=lookup(k)
                if (idx == 0) call fail('CHEXA GRID missing from model.')
                p(:,j)=nodes(idx)%xyz
            end do
            if (.not. all(ieee_is_finite(p))) call fail('CHEXA has non-finite coordinates.')
            do sample=1,17
                if (sample <= 8) then
                    xi=signs(:,sample)*a
                else if (sample <= 16) then
                    xi=signs(:,sample-8)
                else
                    xi=0.0_real64
                end if
                det=jacobian(p,xi)
                if (.not. ieee_is_finite(det) .or. det <= 1.0e-14_real64) &
                    call fail('CHEXA has a non-positive or degenerate sampled Jacobian.')
                min_det=min(min_det,det)
                if (sample <= 8) volume=volume+det
            end do
        end do
        if (.not. ieee_is_finite(volume) .or. volume <= 0.0_real64) call fail('Invalid solid volume.')
        write(*,'(A,ES16.8,A,ES16.8)') 'Solid volume: ',volume,', minimum sampled Jacobian: ',min_det
    end subroutine disk_volume

    real(real64) function jacobian(p,t)
        real(real64), intent(in) :: p(3,8),t(3)
        real(real64) :: m(3,3),dn(3)
        integer :: n,q
        m=0.0_real64
        do n=1,8
            dn(1)=signs(1,n)*(1.0_real64+signs(2,n)*t(2))*(1.0_real64+signs(3,n)*t(3))/8.0_real64
            dn(2)=signs(2,n)*(1.0_real64+signs(1,n)*t(1))*(1.0_real64+signs(3,n)*t(3))/8.0_real64
            dn(3)=signs(3,n)*(1.0_real64+signs(1,n)*t(1))*(1.0_real64+signs(2,n)*t(2))/8.0_real64
            do q=1,3
                m(:,q)=m(:,q)+p(:,n)*dn(q)
            end do
        end do
        jacobian=m(1,1)*(m(2,2)*m(3,3)-m(2,3)*m(3,2)) &
            -m(1,2)*(m(2,1)*m(3,3)-m(2,3)*m(3,1)) &
            +m(1,3)*(m(2,1)*m(3,2)-m(2,2)*m(3,1))
    end function jacobian
end module disk_geometry
