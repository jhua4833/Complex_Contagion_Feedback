/*
   *Copyright:  

   ACEMod (2018--2021), The University of Sydney's invention disclosure CDIP Ref. 2019-123.
   Copyright ©  Oliver Cliff, Cameron Zachreson, Nathan Harding, Kristopher Fair, Mikhail Prokopenko, Mahendarajah Piraveenan

   AMTraC-19 (2020-2021), The University of Sydney's invention disclosure CDIP 2020-018 (2020).
   Copyright ©  Sheryl Chang, Nathan Harding, Cameron Zachreson, Oliver Cliff, Mikhail Prokopenko

   AMTraC-19 (2022-2023), The University of Sydney.
   Copyright ©  Sheryl Chang, Quang Dang Nguyen, Nathan Harding, Cameron Zachreson, Oliver Cliff, Mikhail Prokopenko

   AMTraC-19 (2024), The University of Sydney.
   Copyright ©  Quang Dang Nguyen, Sheryl Chang, Nathan Harding, Cameron Zachreson, Oliver Cliff, Mikhail Prokopenko

   *EndCopyright:
*/

#include "statistical_areas.h"

/* Define the transmission probabilities we declared in the classes (static/constant for each statistical area type) */
std::vector<float> StatisticalLocalArea::independent_transmission_probability_;
std::vector<float> CensusDistrict::independent_transmission_probability_;
std::vector<float> WorkingGroup::independent_transmission_probability_;
std::vector< std::vector< float > > HouseholdCluster::independent_transmission_probability_matrix_;
std::vector< std::vector< float > > Household::independent_transmission_probability_matrix_; 

const std::vector<float> WorkingGroup::ORIG_TR_SIZE_( { 20.0, 450.0, 90.0, 22.6 } );
