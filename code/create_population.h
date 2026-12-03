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

#ifndef  CREATE_POPULATION_H_
#define  CREATE_POPULATION_H_

#include "agent.h"
#include "debug.h"
#include "utils.hpp"

#include <cmath>
#include <cstdarg>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>
#include <memory>
#include <random>

class CreatePopulation {

  private:

  	const static unsigned N_GRADES = 6;
  	const static unsigned N_TEACHERS_PER_CLASS = 3;
  	constexpr static float N_STUDENTS_PER_CLASS = 25.5;

    static void mapCD_SLA_DZ( cd_map_type&, dz_map_type&, sla_map_type&, const std::string& );

    static void mapWG_POW( wg_map_type&, wg_map_type&, dz_map_type&, const std::string& );

    static void addGradesAndClasses( agent_map_type&, wg_map_type&, wg_map_type&, wg_map_type& );

    static bool isConnected(double prob);

  public:
  	static const std::string school_grade_filename, school_student_filename;

    static void readPopulation( agent_map_type&, hh_map_type&, hc_map_type&,
                                  cd_map_type&, dz_map_type&, sla_map_type&,
                                  wg_map_type&, wg_map_type&, wg_map_type&, wg_map_type&,
                                  const std::string&, const std::string&, double, bool );

};

#endif //CREATE_POPULATION_H_
