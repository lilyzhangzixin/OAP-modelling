CXX      = mpic++
CXXFLAGS = -O3 -std=c++17 -I.
LDFLAGS  = -L. -lcuba -lpthread -lm

all:  calculate_Exz_real produce_points_for_scan_3D transform_fields_back

calculate_Exz_real: calculate_Exz_real.cpp cuba_OAP_Exz_real.cpp Params.h integrals.h cuba.h
	$(CXX) $(CXXFLAGS) calculate_Exz_real.cpp cuba_OAP_Exz_real.cpp $(LDFLAGS) -o $@

calculate_Ex_real: calculate_Ex_real.cpp cuba_OAP_Ex_real.cpp Params.h integrals.h cuba.h
	$(CXX) $(CXXFLAGS) calculate_Ex_real.cpp cuba_OAP_Ex_real.cpp $(LDFLAGS) -o $@

calculate_Ex_real_2: calculate_Ex_real.cpp cuba_OAP_Ex_real_2.cpp Params.h integrals.h cuba.h
	$(CXX) $(CXXFLAGS) calculate_Ex_real.cpp cuba_OAP_Ex_real_2.cpp $(LDFLAGS) -o $@

produce_points_for_scan_3D: produce_points_for_scan_3D.cpp Params.h
	$(CXX) $(CXXFLAGS) produce_points_for_scan_3D.cpp -o $@

transform_fields_back: transform_fields_back.cpp Params.h
	$(CXX) $(CXXFLAGS) transform_fields_back.cpp -o $@

clean:
	rm -f calculate_fields_3D calculate_Ex_real produce_points_for_scan_3D transform_fields_back *.o