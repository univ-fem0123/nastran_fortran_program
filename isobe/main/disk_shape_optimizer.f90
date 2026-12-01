program disk_shape_optimizer
    use iso_fortran_env, only: real64, output_unit
    use iso_c_binding, only: c_char, c_int, c_int64_t, c_null_char
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use femap_nastran_update
    use pressure_optimization
    use disk_geometry
    implicit none
    integer, parameter :: modes=20, frequencies=100, face_count=1302
    real(real64), parameter :: young=2800000.0_real64, density=1300.0_real64, poisson=0.3_real64
    real(real64), parameter :: dm=0.002_real64
    real(real64), parameter :: pi=acos(-1.0_real64)
    integer, parameter :: damper_ids(3)=[373,5181,6285]
    interface
        integer(c_int) function get_disk_free_space(directory,available,total,total_free) &
            bind(C,name='GetDiskFreeSpaceExA')
            import :: c_char,c_int,c_int64_t
            character(c_char), intent(in) :: directory(*)
            integer(c_int64_t), intent(out) :: available,total,total_free
        end function
    end interface
    character(2048) :: original_modal, original_static, modal, static, mapping, script, work, arg
    character(2048) :: model_dir, executable, source_dir, output_root
    character(2048) :: initial_modal, initial_static, idir, modal_deck, modal_pch, pressure_deck
    character(2048) :: static_deck, static_pch, coords, next_modal, next_static, unused, response_file
    character(512) :: msg
    character(16) :: label
    type(node_record), allocatable :: nodes(:), other(:), candidate(:)
    type(hex_element), allocatable :: hexes(:), other_hexes(:)
    type(pressure_element), allocatable :: faces(:)
    integer, allocatable :: ids(:), solid_ids(:)
    real(real64), allocatable :: eig(:), vectors(:,:,:), stress(:,:,:), strain(:,:,:)
    real(real64), allocatable :: sensitivity(:,:), pressure(:,:)
    real(real64) :: omega(frequencies), weights(frequencies), compliance(modes), dampers(3,modes)
    real(real64) :: first_eigenvalue, volume, initial_volume, next_volume, massc, objective
    real(real64) :: alpha, beta, cd, ratio, update_scale
    complex(real64) :: response(modes,frequencies), adjoint(modes,frequencies)
    integer :: iterations, iteration, ios, status, i, j, history, force_index, damper_index(3), separator, dt(8)
    integer :: method, settings_unit
    integer(c_int64_t) :: available,total,total_free,required

    iterations=40
    if (command_argument_count() == 1 .or. command_argument_count() == 2) then
        call argument(1,model_dir)
        if (command_argument_count() == 2) then
            call argument(2,arg)
            read(arg,*,iostat=ios) iterations
            if (ios /= 0 .or. iterations < 1 .or. iterations > 500) &
                call fail('Iterations must be an integer from 1 to 500.')
        end if
        call get_command_argument(0,executable,status=ios)
        if (ios /= 0 .or. len_trim(executable)==0) call fail('Cannot locate optimizer executable.')
        separator=index(trim(executable),'\',back=.true.)
        if (separator == 0) then
            source_dir='.'
        else
            source_dir=executable(1:separator-1)
        end if
        original_modal=path(model_dir,'enban6.dat')
        original_static=path(model_dir,'enban6syusei.dat')
        initial_modal=path(source_dir,'disk_templates\modal.dat')
        initial_static=path(source_dir,'disk_templates\static.dat')
        mapping=path(model_dir,'enban6\ele-barenban6.dat')
        script=path(source_dir,'run_femap_iteration.vbs')
        output_root=path(model_dir,'disk_optimization_runs')
    else if (command_argument_count() == 8) then
        call argument(1,original_modal)
        call argument(2,original_static)
        call argument(3,initial_modal)
        call argument(4,initial_static)
        call argument(5,mapping)
        call argument(6,script)
        call argument(7,work)
        call argument(8,arg)
        read(arg,*,iostat=ios) iterations
        if (ios /= 0 .or. iterations < 1 .or. iterations > 500) &
            call fail('Iterations must be an integer from 1 to 500.')
    else
        call fail('Usage: disk_shape_optimizer.exe "model directory" [default_iteration_count]')
    end if
    call read_integer_setting('Objective METHOD (disk supports 2 only)',2,method)
    if (method /= 2) call fail('Disk optimization supports METHOD=2 only.')
    call read_integer_setting('Iterations (1-500)',iterations,iteration)
    if (iteration < 1 .or. iteration > 500) call fail('Iterations must be an integer from 1 to 500.')
    iterations=iteration
    call read_real_setting('Coordinate update scale',1.0_real64,update_scale)
    call read_real_setting('Pressure update ratio',0.0008_real64,ratio)
    if (ratio <= 0.0_real64) call fail('Pressure update ratio must be positive.')
    call read_real_setting('Rayleigh alpha',1.0_real64,alpha)
    call read_real_setting('Rayleigh beta',1.0e-5_real64,beta)
    call read_real_setting('Per-damper Cd',300.0_real64,cd)
    if (alpha < 0.0_real64 .or. beta < 0.0_real64 .or. cd < 0.0_real64) &
        call fail('Damping coefficients must be non-negative.')
    if (.not. ieee_is_finite(dm*ratio*young) .or. dm*ratio*young <= tiny(1.0_real64)) &
        call fail('Pressure ratio produces an invalid mass-control denominator.')
    call require_file(original_modal)
    call require_file(original_static)
    call require_file(initial_modal)
    call require_file(initial_static)
    call require_file(mapping)
    call require_file(script)
    if (command_argument_count() == 1 .or. command_argument_count() == 2) then
        call make_directory_if_needed(output_root)
        call date_and_time(values=dt)
        write(label,'(I4.4,I2.2,I2.2,"_",I2.2,I2.2,I2.2)') dt(1),dt(2),dt(3),dt(5),dt(6),dt(7)
        work=path(output_root,trim(label))
        call make_directory(work)
    end if
    call require_directory(work)
    open(newunit=settings_unit,file=path(work,'settings.txt'),status='new',action='write',iostat=ios)
    if (ios /= 0) call fail('Cannot create settings file.')
    write(settings_unit,'(A,I0)',iostat=ios) 'METHOD=',method
    if (ios /= 0) call fail('Cannot write settings file.')
    write(settings_unit,'(A,I0)',iostat=ios) 'iterations=',iterations
    if (ios /= 0) call fail('Cannot write settings file.')
    write(settings_unit,'(A,ES24.16E3)',iostat=ios) 'coordinate_update_scale=',update_scale
    if (ios /= 0) call fail('Cannot write settings file.')
    write(settings_unit,'(A,ES24.16E3)',iostat=ios) 'pressure_update_ratio=',ratio
    if (ios /= 0) call fail('Cannot write settings file.')
    write(settings_unit,'(A,ES24.16E3)',iostat=ios) 'rayleigh_alpha=',alpha
    if (ios /= 0) call fail('Cannot write settings file.')
    write(settings_unit,'(A,ES24.16E3)',iostat=ios) 'rayleigh_beta=',beta
    if (ios /= 0) call fail('Cannot write settings file.')
    write(settings_unit,'(A,ES24.16E3)',iostat=ios) 'per_damper_cd=',cd
    if (ios /= 0) call fail('Cannot write settings file.')
    write(settings_unit,'(A,ES24.16E3)',iostat=ios) 'modal_solid_young=',young
    if (ios /= 0) call fail('Cannot write settings file.')
    write(settings_unit,'(A,ES24.16E3)',iostat=ios) 'static_solid_young=',young
    if (ios /= 0) call fail('Cannot write settings file.')
    write(settings_unit,'(A)',iostat=ios) 'frequency_definition=dimensionless_cycles_example1'
    if (ios /= 0) call fail('Cannot write settings file.')
    write(settings_unit,'(A)',iostat=ios) 'frequency_weights=uniform_1'
    if (ios /= 0) call fail('Cannot write settings file.')
    write(settings_unit,'(A)',iostat=ios) 'sensitivity_frequency_aggregation=reference_cumulative'
    if (ios /= 0) call fail('Cannot write settings file.')
    close(settings_unit,iostat=ios)
    if (ios /= 0) call fail('Cannot close settings file.')
    if (get_disk_free_space(trim(work)//c_null_char,available,total,total_free) == 0) &
        call fail('Cannot determine free disk space in the output directory.')
    required=(int(iterations,c_int64_t)+1_c_int64_t)*400_c_int64_t*1024_c_int64_t**2 &
        + 2_c_int64_t*1024_c_int64_t**3
    if (available < required) call fail('Insufficient free disk space for retained modal results.')
    write(*,'(A,I0,A,I0)') 'Available bytes: ',available,', conservative required bytes: ',required
    call check_material(original_modal, young, density)
    call check_material(initial_modal, young, density)
    call check_material(original_static, young, density)
    call check_material(initial_static, young, density)
    call check_shell_material(original_static)
    call check_shell_material(initial_static)
    call check_modal_input(original_modal,.true.)
    call check_modal_input(initial_modal,.false.)
    call compare_spc(original_modal, initial_modal, 1)
    call compare_spc(original_static, initial_static, 3)
    call require_basic_grids(original_modal)
    call require_basic_grids(original_static)
    call read_grid_model(original_modal,nodes)
    call read_grid_model(original_static,other)
    call compare_disk_nodes(nodes,other)
    deallocate(other)
    call read_grid_model(initial_modal,other)
    call compare_disk_nodes(nodes,other)
    deallocate(other)
    call read_grid_model(initial_static,other)
    call compare_disk_nodes(nodes,other)
    deallocate(other)
    call require_basic_grids(initial_modal)
    call require_basic_grids(initial_static)
    call read_disk_hexes(original_modal,hexes)
    call read_disk_hexes(original_static,other_hexes)
    call compare_disk_hexes(hexes,other_hexes)
    deallocate(other_hexes)
    call read_disk_hexes(initial_modal,other_hexes)
    call compare_disk_hexes(hexes,other_hexes)
    deallocate(other_hexes)
    call read_disk_hexes(initial_static,other_hexes)
    call compare_disk_hexes(hexes,other_hexes)
    deallocate(other_hexes)
    call read_mapping(mapping,faces,solid_ids)
    call validate_disk_faces(original_static,faces,solid_ids,hexes)
    call validate_disk_faces(initial_static,faces,solid_ids,hexes)
    call disk_volume(nodes,hexes,initial_volume)
    volume=initial_volume
    massc=1.0_real64
    first_eigenvalue=0.0_real64
    weights=1.0_real64
    modal=initial_modal
    static=initial_static
    open(newunit=history,file=path(work,'history.csv'),status='new',action='write',iostat=ios)
    if (ios /= 0) call fail('Cannot create objective history.')
    write(history,'(A)',iostat=ios) 'shape_iteration,volume,mass_control_for_next_update,first_eigenvalue,weighted_kinetic_energy'
    if (ios /= 0) call fail('Cannot write objective history.')
    write(*,'(A,I0)') 'Disk METHOD=2 iterations: ',iterations
    write(*,'(A)') '20 Lanczos modes, 3 fixed-base Y dampers, example 1 frequencies 0.01 to 1.00.'
    write(*,'(A)') 'Uniform weights=1; sensitivity uses reference cumulative frequency aggregation.'
    write(*,'(A,5(1X,ES16.8E3))') 'alpha, beta, Cd, pressure ratio, update scale:', &
        alpha,beta,cd,ratio,update_scale
    write(*,'(A)') 'Initial MASSC=1, DM=0.002.'
    do iteration=1,iterations+1
        if (iteration <= iterations) then
            write(label,'(I4.4)') iteration
            idir=path(work,'iteration_' // trim(label))
        else
            idir=path(work,'final_analysis')
        end if
        call make_directory(idir)
        modal_deck=path(idir,'modal.dat')
        modal_pch=path(idir,'modal.pch')
        call femap(script,modal,'-',modal_deck,modal_pch,idir,'modal','MODAL_DISK')
        call compare_spc(original_modal,modal_deck,1)
        call require_basic_grids(modal_deck)
        call check_material(modal_deck,young,density)
        call check_modal_input(modal_deck,.false.)
        call read_disk_hexes(modal_deck,other_hexes)
        call compare_disk_hexes(hexes,other_hexes)
        deallocate(other_hexes)
        call read_grid_model(modal_deck,other)
        call compare_disk_nodes(nodes,other)
        deallocate(other)
        allocate(ids(size(nodes)))
        ids=nodes%id
        force_index=findloc(ids,3,dim=1)
        do i=1,3
            damper_index(i)=findloc(ids,damper_ids(i),dim=1)
        end do
        if (force_index == 0 .or. any(damper_index == 0)) call fail('Force or damper GRID is missing.')
        call read_modal_pch(modal_pch,ids,faces,modes,young,poisson,eig,vectors,stress,strain,status,msg,solid_ids)
        if (status /= 0) call fail(trim(msg))
        if (any(eig <= 0.0_real64)) call fail('Modal analysis returned a non-positive eigenvalue.')
        if (iteration == 1) first_eigenvalue=eig(1)
        do i=1,frequencies
            omega(i)=2.0_real64*pi*0.01_real64*real(i,real64)
        end do
        do i=1,modes
            compliance(i)=-vectors(force_index,i,2)
            do j=1,3
                dampers(j,i)=vectors(damper_index(j),i,2)
            end do
        end do
        call calculate_method2_responses(eig,compliance,dampers,omega,[cd,cd,cd],alpha,beta, &
            response,adjoint,status,msg)
        if (status /= 0) call fail(trim(msg))
        objective=sum(weights*0.5_real64*omega**2*sum(abs(response)**2,dim=1))
        if (.not. ieee_is_finite(objective)) call fail('Non-finite kinetic objective.')
        response_file=path(idir,'response.csv')
        call write_method1_response(response_file,omega,eig,vectors(force_index,:,2),response,status,msg,3, &
            sqrt(first_eigenvalue))
        if (status /= 0) call fail(trim(msg))
        write(history,'(I0,4(",",ES24.16E3))',iostat=ios) iteration-1,volume,massc,eig(1),objective
        if (ios /= 0) call fail('Cannot write objective history.')
        flush(history,iostat=ios)
        if (ios /= 0) call fail('Cannot flush objective history.')
        write(*,'(A,I0,A,ES16.8,A,ES16.8,A,ES16.8)') &
            'Shape ',iteration-1,': objective=',objective,', volume=',volume,', MASSC=',massc
        if (iteration > iterations) exit
        allocate(sensitivity(face_count,4),pressure(face_count,4))
        call calculate_method2_sensitivity(faces,ids,vectors,stress,strain,weights,omega,response,adjoint, &
            density,alpha,beta,sensitivity,status,msg,.true.)
        if (status /= 0) call fail(trim(msg))
        call calculate_pressure_updates(sensitivity,young,ratio,massc,pressure,status,msg)
        if (status /= 0) call fail(trim(msg))
        pressure_deck=path(idir,'pressure_input.dat')
        call write_pressure_loads(static,pressure_deck,2,faces,pressure,status,msg)
        if (status /= 0) call fail(trim(msg))
        static_deck=path(idir,'static.dat')
        static_pch=path(idir,'static.pch')
        call femap(script,pressure_deck,'-',static_deck,static_pch,idir,'static','STATIC_DISK')
        call compare_spc(original_static,static_deck,3)
        call require_basic_grids(static_deck)
        call check_material(static_deck,young,density)
        call check_shell_material(static_deck)
        call read_disk_hexes(static_deck,other_hexes)
        call compare_disk_hexes(hexes,other_hexes)
        deallocate(other_hexes)
        call validate_disk_faces(static_deck,faces,solid_ids,hexes)
        call read_grid_model(static_deck,other)
        call compare_disk_nodes(nodes,other)
        deallocate(other)
        call read_pch_static_displacements(static_pch,nodes)
        allocate(candidate(size(nodes)))
        candidate=nodes
        do i=1,size(nodes)
            if (.not. all(ieee_is_finite(nodes(i)%displacement))) call fail('Non-finite static displacement.')
            candidate(i)%xyz=nodes(i)%xyz+update_scale*nodes(i)%displacement
        end do
        call disk_volume(candidate,hexes,next_volume)
        coords=path(idir,'coordinates.csv')
        call write_coordinate_updates(coords,nodes,update_scale)
        next_modal=path(idir,'modal_next.dat')
        next_static=path(idir,'static_next.dat')
        unused=path(idir,'export_only.pch')
        call femap(script,modal,coords,next_modal,unused,idir,'modal_next','EXPORT_DISK')
        call femap(script,static_deck,coords,next_static,unused,idir,'static_next','EXPORT_DISK')
        call compare_spc(original_modal,next_modal,1)
        call compare_spc(original_static,next_static,3)
        call require_basic_grids(next_modal)
        call require_basic_grids(next_static)
        call check_material(next_modal,young,density)
        call check_modal_input(next_modal,.false.)
        call check_material(next_static,young,density)
        call check_shell_material(next_static)
        call read_disk_hexes(next_modal,other_hexes)
        call compare_disk_hexes(hexes,other_hexes)
        deallocate(other_hexes)
        call read_disk_hexes(next_static,other_hexes)
        call compare_disk_hexes(hexes,other_hexes)
        deallocate(other_hexes)
        call read_grid_model(next_modal,other)
        call check_rounding(candidate,other)
        deallocate(candidate)
        call disk_volume(other,hexes,next_volume)
        deallocate(nodes)
        call move_alloc(other,nodes)
        call read_grid_model(next_static,other)
        call compare_disk_nodes(nodes,other)
        deallocate(other)
        call validate_disk_faces(next_static,faces,solid_ids,hexes)
        volume=next_volume
        massc=-(volume-initial_volume)/(dm*ratio*young)
        if (.not. ieee_is_finite(massc)) call fail('Mass-control calculation is non-finite.')
        modal=next_modal
        static=next_static
        deallocate(ids,eig,vectors,stress,strain,sensitivity,pressure)
    end do
    close(history,iostat=ios)
    if (ios /= 0) call fail('Cannot close objective history.')
    write(*,'(A)') 'Completed disk optimization. Results: ' // trim(work)
contains
    subroutine read_integer_setting(label,default_value,value)
        character(*),intent(in) :: label
        integer,intent(in) :: default_value
        integer,intent(out) :: value
        character(256) :: input
        integer :: rc
        write(output_unit,'(A,I0,A)',advance='no') trim(label) // ' (default ',default_value,'): '
        flush(output_unit)
        read(*,'(A)',iostat=rc) input
        if (rc /= 0) call fail('Could not read setting: ' // trim(label))
        value=default_value
        if (len_trim(input) == 0) return
        input=adjustl(input)
        if (verify(trim(input),'0123456789+-') /= 0) call fail('Enter a single integer: ' // trim(label))
        read(input,*,iostat=rc) value
        if (rc /= 0) call fail('Enter a single integer: ' // trim(label))
    end subroutine

    subroutine read_real_setting(label,default_value,value)
        character(*),intent(in) :: label
        real(real64),intent(in) :: default_value
        real(real64),intent(out) :: value
        character(256) :: input
        integer :: rc
        write(output_unit,'(A,ES16.8E3,A)',advance='no') trim(label) // ' (default ',default_value,'): '
        flush(output_unit)
        read(*,'(A)',iostat=rc) input
        if (rc /= 0) call fail('Could not read setting: ' // trim(label))
        value=default_value
        if (len_trim(input) == 0) return
        input=adjustl(input)
        if (verify(trim(input),'0123456789+-.eEdD') /= 0) call fail('Enter a single finite number: ' // trim(label))
        read(input,*,iostat=rc) value
        if (rc /= 0 .or. .not. ieee_is_finite(value)) call fail('Enter a single finite number: ' // trim(label))
    end subroutine

    subroutine argument(n,value)
        integer,intent(in) :: n
        character(*),intent(out) :: value
        integer :: rc
        call get_command_argument(n,value,status=rc)
        if (rc /= 0 .or. len_trim(value)==0) call fail('Missing or truncated command-line argument.')
    end subroutine

    subroutine check_shell_material(filename)
        character(*),intent(in) :: filename
        character(512) :: text
        integer :: unit,rc,mid,pid,material,material2,material4,found_mat,found_property
        real(real64) :: e,rho,thickness
        found_mat=0
        found_property=0
        open(newunit=unit,file=filename,status='old',action='read',iostat=rc)
        if (rc /= 0) call fail('Cannot open static shell properties.')
        do
            read(unit,'(A)',iostat=rc) text
            if (rc < 0) exit
            if (rc /= 0) call fail('Cannot read static shell properties.')
            if (trim(adjustl(text(1:8))) == 'MAT1') then
                read(text(9:16),'(I8)',iostat=rc) mid
                if (rc /= 0) call fail('Invalid MAT1 ID.')
                if (mid == 2) then
                    found_mat=found_mat+1
                    e=parse_nastran_real(text(17:24),rc)
                    if (rc /= 0) call fail('Invalid shell material E.')
                    rho=parse_nastran_real(text(41:48),rc)
                    if (rc /= 0) call fail('Invalid shell material density.')
                    if (.not. ieee_is_finite(e) .or. .not. ieee_is_finite(rho) .or. &
                        abs(e-280.0_real64)>1.0e-8_real64 .or. abs(rho-13.0_real64)>1.0e-8_real64) &
                        call fail('Unexpected static shell material.')
                end if
            else if (trim(adjustl(text(1:8))) == 'PSHELL') then
                read(text(9:24),'(2I8)',iostat=rc) pid,material
                if (rc /= 0) call fail('Invalid PSHELL property.')
                if (pid /= 2) cycle
                found_property=found_property+1
                thickness=parse_nastran_real(text(25:32),rc)
                if (rc /= 0) call fail('Invalid PSHELL thickness.')
                read(text(33:40),'(I8)',iostat=rc) material2
                if (rc /= 0) call fail('Invalid PSHELL bending material.')
                read(text(49:56),'(I8)',iostat=rc) material4
                if (rc /= 0) call fail('Invalid PSHELL transverse-shear material.')
                if (.not. ieee_is_finite(thickness) .or. material /= 2 .or. material2 /= 2 .or. material4 /= 2 .or. &
                    abs(thickness-0.01_real64)>1.0e-10_real64) call fail('Unexpected static shell property.')
            end if
        end do
        close(unit)
        if (found_mat /= 1 .or. found_property /= 1) call fail('Static shell material or property is missing.')
    end subroutine

    subroutine check_modal_input(filename,require_force)
        character(*),intent(in) :: filename
        logical,intent(in) :: require_force
        character(512) :: text
        character(8) :: card
        integer :: unit,rc,sid,grid,cid,nforce,k
        real(real64) :: scale,direction(3)
        nforce=0
        open(newunit=unit,file=filename,status='old',action='read',iostat=rc)
        if (rc /= 0) call fail('Cannot open modal excitation model.')
        do
            read(unit,'(A)',iostat=rc) text
            if (rc < 0) exit
            if (rc /= 0) call fail('Cannot read modal excitation model.')
            card=adjustl(text(1:8))
            if (index(card,'CDAMP') == 1 .or. index(card,'CBUSH') == 1 .or. &
                index(card,'CELAS') == 1 .or. trim(card) == 'MOMENT') &
                call fail('Unsupported extra damper, spring, or excitation in modal model.')
            if (trim(card) /= 'FORCE') cycle
            nforce=nforce+1
            read(text(9:32),'(3I8)',iostat=rc) sid,grid,cid
            if (rc /= 0 .or. sid /= 2 .or. grid /= 3 .or. cid /= 0) &
                call fail('Unexpected FORCE set, GRID, or coordinate system.')
            scale=parse_nastran_real(text(33:40),rc)
            if (rc /= 0) call fail('Invalid FORCE scale.')
            do k=1,3
                direction(k)=parse_nastran_real(text(41+(k-1)*8:48+(k-1)*8),rc)
                if (rc /= 0) call fail('Invalid FORCE direction.')
            end do
            if (.not. ieee_is_finite(scale) .or. .not. all(ieee_is_finite(direction))) &
                call fail('FORCE contains non-finite values.')
            if (any(abs(scale*direction-[0.0_real64,-1.0_real64,0.0_real64])>1.0e-12_real64)) &
                call fail('Expected a unit force in the negative Y direction.')
        end do
        close(unit)
        if (require_force .and. nforce /= 1) call fail('Original model must have exactly one FORCE.')
        if (.not. require_force .and. nforce /= 0) call fail('Modal analysis template unexpectedly contains FORCE.')
    end subroutine

    subroutine read_mapping(filename,element,solid)
        character(*),intent(in) :: filename
        type(pressure_element),allocatable,intent(out) :: element(:)
        integer,allocatable,intent(out) :: solid(:)
        integer :: k, unit, rc
        character(512) :: text
        allocate(element(face_count),solid(face_count))
        open(newunit=unit,file=filename,status='old',action='read',iostat=rc)
        if (rc /= 0) call fail('Cannot open reference face mapping.')
        do k=1,16
            read(unit,'(A)',iostat=rc) text
            if (rc /= 0) call fail('Incomplete reference mapping header.')
        end do
        do k=1,face_count
            read(unit,*,iostat=rc) solid(k),element(k)%id,element(k)%node_ids
            if (rc /= 0) call fail('Invalid reference face mapping.')
        end do
        close(unit)
    end subroutine

    subroutine check_rounding(expected,actual)
        type(node_record),intent(in) :: expected(:),actual(:)
        integer :: k,n
        real(real64) :: difference
        if (size(expected) /= size(actual)) call fail('Exported GRID count changed.')
        difference=0.0_real64
        do k=1,size(expected)
            n=findloc(actual%id,expected(k)%id,dim=1)
            if (n == 0) call fail('Exported GRID is missing.')
            difference=max(difference,maxval(abs(expected(k)%xyz-actual(n)%xyz)))
        end do
        if (.not. ieee_is_finite(difference) .or. difference > 0.0001_real64) &
            call fail('Exported coordinates differ excessively from requested updates.')
        write(*,'(A,ES16.8)') 'Maximum FEMAP coordinate rounding: ',difference
    end subroutine

    subroutine check_material(filename,expected_e,expected_rho)
        character(*),intent(in) :: filename
        real(real64),intent(in) :: expected_e,expected_rho
        integer :: unit,rc,mid,found,pid,material
        real(real64) :: e,nu,rho
        logical :: psolid_found
        character(512) :: text
        found=0
        psolid_found=.false.
        open(newunit=unit,file=filename,status='old',action='read',iostat=rc)
        if (rc /= 0) call fail('Cannot open material model.')
        do
            read(unit,'(A)',iostat=rc) text
            if (rc < 0) exit
            if (rc /= 0) call fail('Cannot read material model.')
            if (trim(adjustl(text(1:8))) == 'PSOLID') then
                read(text(9:24),'(2I8)',iostat=rc) pid,material
                if (rc /= 0) call fail('Invalid PSOLID.')
                if (pid == 1 .and. material == 1) psolid_found=.true.
            end if
            if (trim(adjustl(text(1:8))) /= 'MAT1') cycle
            read(text(9:16),'(I8)',iostat=rc) mid
            if (rc /= 0) call fail('Invalid MAT1 ID.')
            if (mid /= 1) cycle
            found=found+1
            e=parse_nastran_real(text(17:24),rc)
            if (rc /= 0) call fail('Invalid MAT1 E.')
            nu=parse_nastran_real(text(33:40),rc)
            if (rc /= 0) call fail('Invalid MAT1 nu.')
            rho=parse_nastran_real(text(41:48),rc)
            if (rc /= 0) call fail('Invalid MAT1 density.')
            if (.not. ieee_is_finite(e) .or. .not. ieee_is_finite(nu) .or. .not. ieee_is_finite(rho) .or. &
                abs(e-expected_e) > expected_e*1.0e-10_real64 .or. abs(nu-poisson) > 1.0e-10_real64 .or. &
                abs(rho-expected_rho) > expected_rho*1.0e-10_real64) call fail('Unexpected disk material properties.')
        end do
        close(unit)
        if (found /= 1 .or. .not. psolid_found) call fail('Disk PSOLID/MAT1 properties are missing or duplicated.')
    end subroutine

    subroutine require_basic_grids(filename)
        character(*),intent(in) :: filename
        character(512) :: text
        integer :: unit,rc,cd_id
        open(newunit=unit,file=filename,status='old',action='read',iostat=rc)
        if (rc /= 0) call fail('Cannot open model for GRID coordinate validation.')
        do
            read(unit,'(A)',iostat=rc) text
            if (rc < 0) exit
            if (rc /= 0) call fail('Cannot read GRID coordinate systems.')
            if (trim(adjustl(text(1:8))) /= 'GRID') cycle
            cd_id=0
            if (len_trim(text(49:56)) > 0) then
                read(text(49:56),'(I8)',iostat=rc) cd_id
                if (rc /= 0) call fail('Invalid GRID output coordinate system.')
            end if
            if (cd_id /= 0) call fail('Disk GRID must use the basic displacement coordinate system.')
        end do
        close(unit)
    end subroutine

    subroutine compare_spc(a,b,set_id)
        character(*),intent(in) :: a,b
        integer,intent(in) :: set_id
        integer,allocatable :: x(:),y(:)
        allocate(x(250000),y(250000))
        call read_spc(a,set_id,x)
        call read_spc(b,set_id,y)
        if (any(x /= y)) call fail('Active SPC constraints changed during FEMAP export.')
    end subroutine

    subroutine read_spc(filename,set_id,bits)
        character(*),intent(in) :: filename
        integer,intent(in) :: set_id
        integer,intent(out) :: bits(:)
        integer :: unit,rc,sid,grid,k,digit,active,eq
        real(real64) :: value
        logical :: active_found
        character(512) :: text,card
        character(8) :: component
        bits=0
        active_found=.false.
        open(newunit=unit,file=filename,status='old',action='read',iostat=rc)
        if (rc /= 0) call fail('Cannot open model for SPC validation.')
        do
            read(unit,'(A)',iostat=rc) text
            if (rc < 0) exit
            if (rc /= 0) call fail('Cannot read SPC constraints.')
            card=adjustl(text)
            if (index(card,'SPC =') == 1) then
                eq=index(card,'=')
                read(card(eq+1:),*,iostat=rc) active
                if (rc /= 0 .or. active /= set_id) call fail('Unexpected active SPC set.')
                active_found=.true.
            end if
            card=adjustl(text(1:8))
            if (trim(card) == 'SPCADD') call fail('Unsupported disk SPCADD card.')
            if (trim(card) == 'SPC1' .or. trim(card) == 'SPC*') call fail('Unsupported disk constraint card.')
            if (trim(card) /= 'SPC') cycle
            read(text(9:24),'(2I8)',iostat=rc) sid,grid
            if (rc /= 0 .or. grid <= 0 .or. grid > size(bits)) call fail('Invalid SPC GRID or set.')
            if (sid /= set_id) cycle
            if (len_trim(text(41:72)) /= 0) call fail('Unsupported two-GRID SPC card.')
            component=adjustl(text(25:32))
            if (len_trim(component) == 0) call fail('Empty SPC component.')
            value=parse_nastran_real(text(33:40),rc)
            if (rc /= 0 .or. .not. ieee_is_finite(value) .or. abs(value) > tiny(value)) &
                call fail('Only finite zero-displacement SPC is supported.')
            do k=1,len_trim(component)
                digit=iachar(component(k:k))-iachar('0')
                if (digit < 1 .or. digit > 6) call fail('Invalid SPC component.')
                bits(grid)=ibset(bits(grid),digit-1)
            end do
        end do
        close(unit)
        if (.not. active_found .or. .not. any(bits /= 0)) call fail('Active SPC set not found.')
    end subroutine

    subroutine femap(vbs,input,coordinates,output,pch,dir,job,mode)
        character(*),intent(in) :: vbs,input,coordinates,output,pch,dir,job,mode
        character(16000) :: cmd
        character(256) :: err
        integer :: command_status,exit_status
        cmd='cscript.exe //nologo '//quote(vbs)//' '//quote(input)//' '//quote(coordinates)//' '// &
            quote(output)//' '//quote(pch)//' '//quote(dir)//' '//quote(job)//' '//quote(mode)
        call execute_command_line(trim(cmd),cmdstat=command_status,exitstat=exit_status,cmdmsg=err)
        if (command_status /= 0) call fail('Cannot start FEMAP script: '//trim(err))
        if (exit_status /= 0) call fail('FEMAP operation failed: '//trim(job))
        call require_file(output)
        if (mode /= 'EXPORT_DISK') call require_file(pch)
    end subroutine

    function quote(value) result(q)
        character(*),intent(in) :: value
        character(:),allocatable :: q
        if (index(value,'"') /= 0) call fail('Paths may not contain double quotes.')
        q='"'//trim(value)//'"'
    end function

    function path(directory,name) result(value)
        character(*),intent(in) :: directory,name
        character(2048) :: value
        if (len_trim(directory)+len_trim(name)+1 > len(value)) call fail('Generated path is too long.')
        value=trim(directory)//'\'//trim(name)
    end function

    subroutine require_file(filename)
        character(*),intent(in) :: filename
        logical :: exists
        inquire(file=trim(filename),exist=exists)
        if (.not. exists) call fail('Required file not found: '//trim(filename))
    end subroutine

    subroutine require_directory(directory)
        character(*),intent(in) :: directory
        logical :: exists
        inquire(file=trim(directory)//'\.',exist=exists)
        if (.not. exists) call fail('Output directory not found: '//trim(directory))
    end subroutine

    subroutine make_directory(directory)
        character(*),intent(in) :: directory
        integer :: cs,es
        character(256) :: error_text
        call execute_command_line('mkdir '//quote(directory),cmdstat=cs,exitstat=es,cmdmsg=error_text)
        if (cs /= 0 .or. es /= 0) call fail('Cannot create iteration directory: '//trim(directory))
    end subroutine

    subroutine make_directory_if_needed(directory)
        character(*),intent(in) :: directory
        logical :: exists
        inquire(file=trim(directory)//'\.',exist=exists)
        if (.not. exists) call make_directory(directory)
    end subroutine
end program disk_shape_optimizer
