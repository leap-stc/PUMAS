module module_neural_net
    use netcdf
    use pumas_kinds, only: r8=>kind_r8
    use, intrinsic :: iso_fortran_env, only : real32
    ! TorchScript (.pt) networks are evaluated through FTorch, as for the YOG scheme.
    ! Without USE_FTORCH the interface provides stubs that abort if called.
    use FTorch_cesm_interface, only : torch_kCPU, torch_tensor, torch_model, torch_tensor_from_array
    use FTorch_cesm_interface, only : torch_model_load, torch_model_forward, torch_delete

    implicit none

contains

    subroutine load_quantile_scale_values(filename, scale_values, iulog, errstring)
        character(len = *), intent(in) :: filename
        real(kind = r8), allocatable, intent(out) :: scale_values(:, :)
        integer,          intent(in)  :: iulog
        character(128),   intent(out) :: errstring  ! output status (non-blank for error return)

        real(kind = r8), allocatable :: temp_scale_values(:, :)
        character(len=8) :: quantile_dim_name = "quantile"
        character(len=7) :: column_dim_name = "column"
        character(len=9) :: ref_var_name = "reference"
        character(len=9) :: quant_var_name = "quantiles"
        integer :: ncid, quantile_id, column_id, quantile_dim, column_dim, ref_var_id, quant_var_id

        errstring = ''

        call check(nf90_open(filename, nf90_nowrite, ncid),errstring)
        if (trim(errstring) /= '') return
        call check(nf90_inq_dimid(ncid, quantile_dim_name, quantile_id),errstring)
        if (trim(errstring) /= '') return
        call check(nf90_inq_dimid(ncid, column_dim_name, column_id),errstring)
        if (trim(errstring) /= '') return
        call check(nf90_inquire_dimension(ncid, quantile_id, &
                quantile_dim_name, quantile_dim),errstring)
        if (trim(errstring) /= '') return
        call check(nf90_inquire_dimension(ncid, column_id, &
                column_dim_name, column_dim),errstring)
        if (trim(errstring) /= '') return
        allocate(scale_values(quantile_dim, column_dim + 1))
        allocate(temp_scale_values(column_dim + 1, quantile_dim))
        call check(nf90_inq_varid(ncid, ref_var_name, ref_var_id),errstring)
        if (trim(errstring) /= '') return
        write(iulog,*) "load ref var"
        call check(nf90_get_var(ncid, ref_var_id, temp_scale_values(1, :)),errstring)
        if (trim(errstring) /= '') return
        call check(nf90_inq_varid(ncid, quant_var_name, quant_var_id),errstring)
        if (trim(errstring) /= '') return
        write(iulog,*) "load quant var"
        call check(nf90_get_var(ncid, quant_var_id, temp_scale_values(2:column_dim + 1, :)),errstring)
        if (trim(errstring) /= '') return
        scale_values = transpose(temp_scale_values)
        call check(nf90_close(ncid),errstring)
        if (trim(errstring) /= '') return
    end subroutine load_quantile_scale_values

    subroutine linear_interp_forward(x_in, xs, ys, y_in)
        real(kind = r8), dimension(:), intent(in) :: x_in
        real(kind = r8), dimension(:), intent(in) :: xs
        real(kind = r8), dimension(:), intent(in) :: ys
        real(kind = r8), dimension(size(x_in, 1)), intent(out) :: y_in
        integer :: i, j, jl, jr, x_in_size, xs_size, x_pos
        real(kind = r8) :: slope
        x_in_size = size(x_in)
        xs_size = size(xs)
        do i = 1, x_in_size
            call binary_search_left(xs, x_in(i), jl)
            call binary_search_right(xs, x_in(i), jr)
            j = (jl + jr) / 2
            if ((j == 1) .or. (j == xs_size) .or. (xs(j + 1) - xs(j) == 0)) then
                y_in(i) = ys(j)
            else
                slope = (ys(j + 1) - ys(j)) / (xs(j + 1) - xs(j))
                y_in(i) = slope * (x_in(i) - xs(j)) + ys(j)
            end if
        end do
    end subroutine linear_interp_forward

    subroutine linear_interp_inverse(x_in, xs, ys, y_in)
        real(kind = r8), dimension(:), intent(in) :: x_in
        real(kind = r8), dimension(:), intent(in) :: xs
        real(kind = r8), dimension(:), intent(in) :: ys
        real(kind = r8), dimension(size(x_in, 1)), intent(out) :: y_in
        integer :: i, j, x_in_size, xs_size, x_pos
        real(kind = r8) :: slope
        x_in_size = size(x_in)
        xs_size = size(xs)
        do i = 1, x_in_size
            call binary_search_left(xs, x_in(i), j)
            if ((j == 1) .or. (j == xs_size) .or. (xs(j + 1) - xs(j) == 0)) then
                y_in(i) = ys(j)
            else
                slope = (ys(j + 1) - ys(j)) / (xs(j + 1) - xs(j))
                y_in(i) = slope * (x_in(i) - xs(j)) + ys(j)
            end if
        end do
    end subroutine linear_interp_inverse

    subroutine binary_search_left(x, target_val, val_index)
        ! binary_search_left finds the leftmost index to insert
        ! the target value in a sorted array x and returns
        ! that index in val_index.
        real(kind = r8), dimension(:), intent(in) :: x
        real(kind = r8), intent(in) :: target_val
        integer, intent(out) :: val_index
        integer :: min_idx, max_idx, mid_idx
        real(kind = r8) :: mid_val
        min_idx = 1
        max_idx = size(x)
        mid_val = 1
        mid_idx = 1
        if (target_val <= x(min_idx)) then
            max_idx = min_idx
        end if
        do while (min_idx < max_idx)
            mid_idx = min_idx + (max_idx - min_idx) / 2
            mid_val = x(mid_idx)
            if (mid_val < target_val) then
                min_idx = mid_idx + 1
            else if (mid_val >= target_val) then
                max_idx = mid_idx - 1
            end if
        end do
        val_index = min_idx
    end subroutine binary_search_left

    subroutine binary_search_right(x, target_val, val_index)
        ! binary_search_right finds the rightmost index to insert
        ! the target value in a sorted array x and returns
        ! that index in val_index.
        real(kind = r8), dimension(:), intent(in) :: x
        real(kind = r8), intent(in) :: target_val
        integer, intent(out) :: val_index
        integer :: min_idx, max_idx, mid_idx
        real(kind = r8) :: mid_val
        min_idx = 1
        max_idx = size(x)
        mid_idx = 1
        if (target_val >= x(max_idx)) then
            min_idx = max_idx
        end if
        do while (min_idx < max_idx)
            mid_idx = min_idx + (max_idx - min_idx) / 2
            mid_val = x(mid_idx)
            if (mid_val <= target_val) then
                min_idx = mid_idx + 1
            else if (mid_val > target_val) then
                max_idx = mid_idx - 1
            end if
        end do
        val_index = max_idx
    end subroutine binary_search_right

    subroutine quantile_transform(x_inputs, scale_values, x_transformed)
        real(kind = r8), dimension(:, :), intent(in) :: x_inputs
        real(kind = r8), dimension(:, :), intent(in) :: scale_values
        real(kind = r8), dimension(size(x_inputs, 1), size(x_inputs, 2)), intent(out) :: x_transformed
        integer :: j, x_size, scale_size
        x_size = size(x_inputs, 1)
        scale_size = size(scale_values, 1)
        do j = 1, size(x_inputs, 2)
            call linear_interp_forward(x_inputs(:, j), scale_values(:, j + 1), &
                    scale_values(:, 1), x_transformed(:, j))
        end do
    end subroutine quantile_transform

    subroutine quantile_inv_transform(x_inputs, scale_values, x_transformed)
        real(kind = r8), dimension(:, :), intent(in) :: x_inputs
        real(kind = r8), dimension(:, :), intent(in) :: scale_values
        real(kind = r8), dimension(size(x_inputs, 1), size(x_inputs, 2)), intent(out) :: x_transformed
        integer :: j, x_size, scale_size
        x_size = size(x_inputs, 1)
        scale_size = size(scale_values, 1)
        do j = 1, size(x_inputs, 2)
            call linear_interp_inverse(x_inputs(:, j), scale_values(:, 1), scale_values(:, j + 1), x_transformed(:, j))
        end do
    end subroutine quantile_inv_transform

    subroutine init_neural_net_ftorch(filename, model_ftorch, iulog, errstring)
        ! init_neural_net_ftorch
        ! Description: Loads a TorchScript neural network (.pt file) with FTorch.
        !
        ! Input:
        ! filename: Full path to the TorchScript file
        !
        ! Output:
        ! model_ftorch: FTorch model handle
        character(len=*),  intent(in)    :: filename
        type(torch_model), intent(inout) :: model_ftorch
        integer,           intent(in)    :: iulog
        character(128),    intent(out)   :: errstring  ! output status (non-blank for error return)

        errstring = ''
        write(iulog,*) "load neural network with FTorch " // filename
        call torch_model_load(model_ftorch, trim(filename), torch_kCPU)
    end subroutine init_neural_net_ftorch

    subroutine neural_net_predict_ftorch(input, model_ftorch, prediction)
        ! neural_net_predict_ftorch
        ! Description: generate predictions for all rows of input with one FTorch forward pass.
        ! The TorchScript network works in single precision.
        !
        ! Args:
        ! input (input): 2D array of input values. Each row is a separate instance and each column is a model input.
        ! model_ftorch (input): FTorch model loaded by init_neural_net_ftorch
        ! prediction (output): The prediction of the neural network as a 2D array of dimension (examples, outputs)
        real(kind=r8),     intent(in)  :: input(:, :)
        type(torch_model), intent(in)  :: model_ftorch
        real(kind=r8),     intent(out) :: prediction(:, :)

        real(real32), allocatable, target :: in_data(:, :), out_data(:, :)
        type(torch_tensor), dimension(1) :: in_tensor, out_tensor
        integer :: layout(2)

        allocate(in_data(size(input, 1), size(input, 2)))
        allocate(out_data(size(prediction, 1), size(prediction, 2)))
        in_data = real(input, real32)
        ! Same index order in Fortran and Torch: tensor shape is (examples, inputs)
        layout = [1, 2]
        call torch_tensor_from_array(in_tensor(1), in_data, layout, torch_kCPU)
        call torch_tensor_from_array(out_tensor(1), out_data, layout, torch_kCPU)
        call torch_model_forward(model_ftorch, in_tensor, out_tensor)
        prediction = real(out_data, r8)
        call torch_delete(in_tensor(1))
        call torch_delete(out_tensor(1))
        deallocate(in_data, out_data)
    end subroutine neural_net_predict_ftorch

    subroutine standard_scaler_transform(input_data, scale_values, transformed_data, errstring)
        ! Perform z-score normalization of input_data table. Equivalent to scikit-learn StandardScaler.
        !
        ! Inputs:
        !   input_data: 2D array where rows are examples and columns are variables
        !   scale_values: 2D array where rows are the input variables and columns are mean and standard deviation
        ! Output:
        !   transformed_data: 2D array with the same shape as input_data containing the transformed values.
        real(r8), intent(in) :: input_data(:, :)
        real(r8), intent(in) :: scale_values(:, :)
        real(r8), intent(out) :: transformed_data(size(input_data, 1), size(input_data, 2))
        character(128),   intent(out) :: errstring  ! output status (non-blank for error return)
        integer :: i

        errstring = ''
        if (size(input_data, 2) /= size(scale_values, 1)) then
            write(errstring,*) "Size mismatch between input data and scale values", size(input_data, 2), size(scale_values, 1)
            return
        end if
        do i=1, size(input_data, 2)
            transformed_data(:, i) = (input_data(:, i) - scale_values(i, 1)) / scale_values(i, 2)
        end do
    end subroutine standard_scaler_transform

    subroutine load_scale_values(filename, num_inputs, scale_values)
        character(len=*), intent(in) :: filename
        integer, intent(in) :: num_inputs
        real(r8), intent(out) :: scale_values(num_inputs, 2)
        character(len=40) :: row_name
        integer :: isu, i
        isu = 2
        open(isu, file=filename, access="sequential", form="formatted")
        read(isu, "(A)")
        do i=1, num_inputs
            read(isu, *) row_name, scale_values(i, 1), scale_values(i, 2)
        end do
        close(isu)
    end subroutine load_scale_values


    subroutine standard_scaler_inverse_transform(input_data, scale_values, transformed_data, errstring)
        ! Perform inverse z-score normalization of input_data table. Equivalent to scikit-learn StandardScaler.
        !
        ! Inputs:
        !   input_data: 2D array where rows are examples and columns are variables
        !   scale_values: 2D array where rows are the input variables and columns are mean and standard deviation
        ! Output:
        !   transformed_data: 2D array with the same shape as input_data containing the transformed values.
        real(r8), intent(in) :: input_data(:, :)
        real(r8), intent(in) :: scale_values(:, :)
        real(r8), intent(out) :: transformed_data(size(input_data, 1), size(input_data, 2))
        character(128),   intent(out) :: errstring  ! output status (non-blank for error return)
        integer :: i
        if (size(input_data, 2) /= size(scale_values, 1)) then
            write(errstring,*) "Size mismatch between input data and scale values", size(input_data, 2), size(scale_values, 1)
            return
        end if
        do i=1, size(input_data, 2)
            transformed_data(:, i) = input_data(:, i) * scale_values(i, 2) + scale_values(i, 1)
        end do
    end subroutine standard_scaler_inverse_transform

    subroutine minmax_scaler_transform(input_data, scale_values, transformed_data, errstring)
        ! Perform min-max scaling of input_data table. Equivalent to scikit-learn MinMaxScaler.
        !
        ! Inputs:
        !   input_data: 2D array where rows are examples and columns are variables
        !   scale_values: 2D array where rows are the input variables and columns are min and max.
        ! Output:
        !   transformed_data: 2D array with the same shape as input_data containing the transformed values.
        real(r8), intent(in) :: input_data(:, :)
        real(r8), intent(in) :: scale_values(:, :)
        real(r8), intent(out) :: transformed_data(size(input_data, 1), size(input_data, 2))
        character(128),   intent(out) :: errstring  ! output status (non-blank for error return)

        integer :: i
        if (size(input_data, 2) /= size(scale_values, 1)) then
            write(errstring,*) "Size mismatch between input data and scale values", size(input_data, 2), size(scale_values, 1)
            return
        end if
        do i=1, size(input_data, 2)
            transformed_data(:, i) = (input_data(:, i) - scale_values(i, 1)) / (scale_values(i, 2) - scale_values(i ,1))
        end do
    end subroutine minmax_scaler_transform

    subroutine minmax_scaler_inverse_transform(input_data, scale_values, transformed_data, errstring)
        ! Perform inverse min-max scaling of input_data table. Equivalent to scikit-learn MinMaxScaler.
        !
        ! Inputs:
        !   input_data: 2D array where rows are examples and columns are variables
        !   scale_values: 2D array where rows are the input variables and columns are min and max.
        ! Output:
        !   transformed_data: 2D array with the same shape as input_data containing the transformed values.
        real(r8), intent(in) :: input_data(:, :)
        real(r8), intent(in) :: scale_values(:, :)
        real(r8), intent(out) :: transformed_data(size(input_data, 1), size(input_data, 2))
        character(128),   intent(out) :: errstring  ! output status (non-blank for error return)

        integer :: i
        if (size(input_data, 2) /= size(scale_values, 1)) then
            write(errstring,*) "Size mismatch between input data and scale values", size(input_data, 2), size(scale_values, 1)
            return
        end if
        do i=1, size(input_data, 2)
            transformed_data(:, i) = input_data(:, i) * (scale_values(i, 2) - scale_values(i ,1)) + scale_values(i, 1)
        end do
    end subroutine minmax_scaler_inverse_transform

    subroutine check(status, errstring)
        ! Check for netCDF errors
        integer, intent ( in) :: status
        character(128),   intent(out) :: errstring  ! output status (non-blank for error return)

        errstring = ''
        if(status /= nf90_noerr) then
          errstring = trim(nf90_strerror(status))
        end if
    end subroutine check

end module module_neural_net
