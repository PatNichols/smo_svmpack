program svmtask
use svm_options_mod
use smo_solver_mod
use svm_classify_mod
use svm_data_mod
use omp_lib

type(svm_options_t) :: opts
type(svm_data_t) :: data
type(smo_solver_t) :: solver
integer :: r,tid,nth

    call opts%init()
!$omp parallel 
    nth =  omp_get_num_threads()	
!$omp end parallel 
    write(error_unit,*)'openmp # of threads = ',nth
    if ( opts%nthreads /= 0) then
       write(error_unit,*)'# of threads for options is ',opts%nthreads,' openmp wants ',nth  
!$omp parallel
       call omp_set_num_threads(opts%nthreads)
!$omp end parallel       
    end if
!$omp parallel 
    nth =  omp_get_num_threads()	
!$omp end parallel 
    write(error_unit,*)"final # of threads = ",nth
    opts%nthreads = nth    
    if (opts%task == 0) then
       call data%read(opts%data_file)
       r =  solver%train(opts,data)
   else
       call svm_validate(opts)
    end if
end program