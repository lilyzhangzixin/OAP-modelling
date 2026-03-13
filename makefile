CXX      = mpic++
CXXFLAGS = -O3 -std=c++17 -I.
LDFLAGS  = -L. -lcuba -lpthread -lm

all: calculate_fields_3D produce_points_for_scan_3D transform_fields_back lorentz_transform_position

calculate_fields_3D: calculate_fields_3D.cpp cuba_OAP_EBcomponents.cpp Params.h integrals.h cuba.h
	$(CXX) $(CXXFLAGS) calculate_fields_3D.cpp cuba_OAP_EBcomponents.cpp $(LDFLAGS) -o $@

produce_points_for_scan_3D: produce_points_for_scan_3D.cpp Params.h
	$(CXX) $(CXXFLAGS) produce_points_for_scan_3D.cpp -o $@

lorentz_transform_position: lorentz_transform_position.cpp
	$(CXX) $(CXXFLAGS) lorentz_transform_position.cpp -o $@

transform_fields_back: transform_fields_back.cpp Params.h
	$(CXX) $(CXXFLAGS) transform_fields_back.cpp -o $@

clean:
	rm -f calculate_fields_3D produce_points_for_scan_3D lorentz_transform_position transform_fields_back *.o