module tau_neural_net_quantile

    use pumas_kinds,   only: r8=>kind_r8

    use module_neural_net, only : load_quantile_scale_values
    use module_neural_net, only : quantile_transform, quantile_inv_transform
    use module_neural_net, only : init_neural_net_ftorch, neural_net_predict_ftorch
    use FTorch_cesm_interface, only : torch_model
    use tester, only : write_test_values

    implicit none
    integer, parameter, public :: i8 = selected_int_kind(18)
    integer, parameter :: num_inputs = 9
    integer, parameter :: num_outputs = 3

    ! Neural network and scale values saved within the scope of the module.
    ! Need to call initialize_tau_emulators to load weights and tables from disk.
    ! The quantile network is a TorchScript (.pt) file run through FTorch.
    type(torch_model), save :: q_all_ftorch
    real(r8), dimension(:, :), allocatable, save :: input_scale_values
    real(r8), dimension(:, :), allocatable, save :: output_scale_values
contains


    subroutine initialize_tau_emulators( stochastic_emulated_filename_quantile, stochastic_emulated_filename_input_scale, &
                                         stochastic_emulated_filename_output_scale, iulog, errstring)

    ! Load neural network netCDF files and scaling values. Values are placed in to emulators,
    ! input_scale_values, and output_scale_values.
    character(len=*), intent(in) ::  stochastic_emulated_filename_quantile, stochastic_emulated_filename_input_scale, &
                                     stochastic_emulated_filename_output_scale
    integer,          intent(in)  :: iulog
    character(128),   intent(out) :: errstring  ! output status (non-blank for error return)

        errstring = ''

        write(iulog,*) "Begin loading neural nets"
        write(iulog,*) "emulated filepath is ", stochastic_emulated_filename_quantile
        write(iulog,*) "input filepath is ", stochastic_emulated_filename_input_scale
        write(iulog,*) "output filepath is ", stochastic_emulated_filename_output_scale
        call init_neural_net_ftorch(trim(stochastic_emulated_filename_quantile), q_all_ftorch, iulog, errstring)
        if (trim(errstring) /= '') return
        write(iulog,*) "End loading neural nets"
        ! Load the scale values from a csv file.
        call load_quantile_scale_values(trim(stochastic_emulated_filename_input_scale), input_scale_values, iulog, errstring)
        call load_quantile_scale_values(trim(stochastic_emulated_filename_output_scale), output_scale_values, iulog, errstring)
        write(iulog,*) "Loaded neural nets scaling values"

    end subroutine initialize_tau_emulators


    subroutine tau_emulated_cloud_rain_interactions(qc, nc, qr, nr, pgam, lamc, lamr, n0r, rho, lcldm, &
            precip_frac, mgncol, q_small, qc_tend, qr_tend, nc_tend, nr_tend)
        ! Calculates emulated tau microphysics tendencies from neural networks.
        !
        ! Input args:
        !   qc: cloud water mixing ratio in kg kg-1
        !   nc: cloud water number concentration in particles m-3
        !   qr: rain water mixing ratio in kg kg-1
        !   nr: rain water number concentration in particles m-3
        !   pgam: cloud liquid droplet size parameter
        !   lamc: cloud liquid size distribution parameter (slope)
        !   n0r: rain size parameter (intercept)
        !   lamr: rain size parameter (slope)
        !   rho: density of air in kg m-3
        !   q_small: minimum cloud water mixing ratio value for running the microphysics
        !   mgncol: MG number of grid cells in vertical column
        ! Output args:
        !    qc_tend: qc tendency
        !    qr_tend: qr tendency
        !    nc_tend: nc tendency
        !    nr_tend: nr tendency
        !
        integer, intent(in) :: mgncol
        real(r8), dimension(mgncol), intent(in) :: qc, qr, nc, nr, pgam, lamc, n0r, lamr, rho, lcldm, precip_frac
        real(r8), intent(in) :: q_small
        real(r8), dimension(mgncol), intent(out) :: qc_tend, qr_tend, nc_tend, nr_tend
        integer(i8) :: i
        integer :: n_active
        integer, dimension(mgncol) :: active
        real(r8), dimension(:, :), allocatable :: batch_inputs, batch_quantile_inputs
        real(r8), dimension(:, :), allocatable :: batch_quantile_outputs, batch_outputs

        ! All cells with cloud water go through the network together in one FTorch call.
        qc_tend = 0._r8
        qr_tend = 0._r8
        nc_tend = 0._r8
        nr_tend = 0._r8
        n_active = 0
        do i = 1, mgncol
            if (qc(i) >= q_small) then
                n_active = n_active + 1
                active(n_active) = int(i)
            end if
        end do
        if (n_active == 0) return
        allocate(batch_inputs(n_active, num_inputs), batch_quantile_inputs(n_active, num_inputs))
        allocate(batch_quantile_outputs(n_active, num_outputs), batch_outputs(n_active, num_outputs))
        batch_inputs(:, 1) = qc(active(1:n_active))
        batch_inputs(:, 2) = qr(active(1:n_active))
        batch_inputs(:, 3) = nc(active(1:n_active))
        batch_inputs(:, 4) = nr(active(1:n_active))
        batch_inputs(:, 5) = pgam(active(1:n_active))
        batch_inputs(:, 6) = lamc(active(1:n_active))
        batch_inputs(:, 7) = lamr(active(1:n_active))
        batch_inputs(:, 8) = n0r(active(1:n_active))
        batch_inputs(:, 9) = rho(active(1:n_active))

        call quantile_transform(batch_inputs, input_scale_values, batch_quantile_inputs)

        call neural_net_predict_ftorch(batch_quantile_inputs, q_all_ftorch, batch_quantile_outputs)

        call quantile_inv_transform(batch_quantile_outputs, output_scale_values, batch_outputs)

        qc_tend(active(1:n_active)) = batch_outputs(:, 1)
        qr_tend(active(1:n_active)) = -batch_outputs(:, 1)
        nc_tend(active(1:n_active)) = batch_outputs(:, 2)
        nr_tend(active(1:n_active)) = batch_outputs(:, 3)
        deallocate(batch_inputs, batch_quantile_inputs, batch_quantile_outputs, batch_outputs)

    end subroutine tau_emulated_cloud_rain_interactions
end module tau_neural_net_quantile
