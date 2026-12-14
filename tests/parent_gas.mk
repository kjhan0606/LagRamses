test_parent_gas.o: ../tests/test_parent_gas.f90 init_flow_fine.o init_time.kjhan.o
	$(F90) $(FFLAGS) -c $< -o $@
test_parent_gas: $(MODOBJ) $(AMRLIB) $(CUDA_OBJS) test_parent_gas.o
	$(F90) $^ -o $@ $(LIBS)
