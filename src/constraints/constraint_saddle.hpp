/* ***************************************************************************
 *
 *  Copyright (C) 2013-2016 University of Dundee
 *  All rights reserved. 
 *
 *  This file is part of SAMoS (Soft Active Matter on Surfaces) program.
 *
 *  SAMoS is free software; you can redistribute it and/or modify
 *  it under the terms of the GNU General Public License as published by
 *  the Free Software Foundation; either version 2 of the License, or
 *  (at your option) any later version.
 *
 *  SAMoS is distributed in the hope that it will be useful,
 *  but WITHOUT ANY WARRANTY; without even the implied warranty of
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 *  GNU General Public License for more details.
 *
 *  You should have received a copy of the GNU General Public License
 *  along with this program.  If not, see <http://www.gnu.org/licenses/>.
 *
 * ****************************************************************************/

/*!
 * \file constraint_saddle.hpp
 * \date 25-Dec-2026
 * \brief Declaration of ConstraintSaddle class.
 */ 

#ifndef __CONSTRAINT_SADDLE_HPP__
#define __CONSTRAINT_SADDLE_HPP__

#include <cmath>
#include <algorithm>

#include "system.hpp"
#include "params.hpp"
#include "constraint.hpp"


/*! Enforces all particles to be on a saddle (hyperbolic paraboloid) with a circular rim.
 *  The surface is given in the implicit form as
 *  \f$ f(x,y,z) = \frac{x^2-y^2}{2R} - z \f$ for \f$ x^2 + y^2 \le \rho^2 \f$,
 *  where \f$ R \f$ is the radius of both principal curvatures at the centre (the Gaussian curvature there
 *  is \f$ -1/R^2 \f$) and \f$ \rho \f$ is the radius of the rim (parameter "rim"). A particle that crosses 
 *  the rim is put back on it and the component of its velocity that points outwards is reversed.
*/
class ConstraintSaddle : public Constraint
{
public:
  
  //! Constructor
  //! \param sys pointer to the system object
  //! \param msg Pointer to the internal state messenger
  //! \param param parameters that define the manifolds (radius of curvature R and radius of the rim)
  ConstraintSaddle(SystemPtr sys, MessengerPtr msg, pairs_type& param) : Constraint(sys,msg,param)
  { 
    BoxPtr box = m_system->get_box();
    if (param.find("R") == param.end())
    {
      m_msg->msg(Messenger::WARNING,"Saddle constraint. Radius of curvature (R) has not been set. Assuming 10.0");
      m_R = 10.0;
    }
    else
    {
      m_msg->msg(Messenger::INFO,"Saddle constraint. Radius of curvature set to "+param["R"]+".");
      m_R = lexical_cast<double>(param["R"]);
    }
    if (!(m_R > 0.0))
    {
      m_msg->msg(Messenger::ERROR,"Saddle constraint. Radius of curvature has to be positive.");
      throw runtime_error("Saddle constraint. Radius of curvature has to be positive.");
    }
    m_msg->write_config("constraint.saddle.R",lexical_cast<string>(m_R));
    if (param.find("rim") == param.end())
    {
      m_rim = 0.5*std::min(box->Lx,box->Ly);
      m_msg->msg(Messenger::WARNING,"Saddle constraint. Radius of the rim has not been set. Assuming half of the shorter box side, "+lexical_cast<string>(m_rim)+".");
    }
    else
    {
      m_msg->msg(Messenger::INFO,"Saddle constraint. Radius of the rim set to "+param["rim"]+".");
      m_rim = lexical_cast<double>(param["rim"]);
    }
    if (!(m_rim > 0.0) || m_rim > 0.5*std::min(box->Lx,box->Ly) || m_rim*m_rim/m_R > box->Lz)
    {
      m_msg->msg(Messenger::ERROR,"Saddle constraint. The saddle does not fit into the simulation box.");
      throw runtime_error("Saddle constraint. The saddle does not fit into the simulation box.");
    }
    m_msg->write_config("constraint.saddle.rim",lexical_cast<string>(m_rim));
  }
  
  //! Enforce constraint
  void enforce(Particle&);
  
  //! Computes normal to the surface
  void compute_normal(Particle&, double&, double&, double&); 
   
  // Computer gradient at a point
  void compute_gradient(Particle&, double&, double&, double&);
  
  // Value of the constraint
  double constraint_value(Particle&); 
    
private:
  
  double m_R;       //!< Radius of curvature at the centre
  double m_rim;     //!< Radius of the circular rim
  
};

typedef shared_ptr<ConstraintSaddle> ConstraintSaddlePtr;  //!< Shared pointer to the Constraint object

#endif
