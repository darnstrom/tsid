#include "tsid/solvers/solver-HQP-daqp.hpp"
#include "tsid/math/utils.hpp"
#include "tsid/utils/stop-watch.hpp"

#include <limits>

using namespace tsid::math;
using namespace tsid::solvers;
using namespace Eigen;

namespace tsid {
namespace solvers {

SolverDAQP::SolverDAQP(const std::string& name)
    : SolverHQPBase(name),
{
  m_n = 0;
  m_nc = 0;
}

void SolverDAQP::sendMsg(const std::string& s) {
  std::cout << "[SolverDAQP." << m_name << "] " << s << std::endl;
}

void SolverDAQP::resize(unsigned int n, unsigned int neq, unsigned int nin) {
  unsigned int nc = neq + nin;

  const bool resizeVar = n != m_n;
  const bool resizeEqIn = (resizeVar || nc != m_nc);

  if (resizeEqIn) {
#ifndef NDEBUG
    sendMsg("Resizing equality-inequality constraints from " + toString(m_nc) +
            " to " + toString(nc));
#endif
    m_A.resize(nc, n);
    m_bl.resize(nc);
    m_bu.resize(nc);
  }
  m_n = n;
  m_nc = nc;
}

void SolverDAQP::retrieveQPData(const HQPData& problemData,
                                  const bool /*hessianRegularization*/) {
  // Compute the constraint matrix sizes
  unsigned int nin = 0, neq = 0;
  int level = 0;
  for (HQPData::const_iterator cl = problemData.begin(); cl != problemData.end(); cl++) {
  if (cl.size() > 0) {
    const unsigned int n = cl->second->cols();
    for (ConstraintLevel::const_iterator it = cl->second->begin(); it != cl->second->end();
            it++) {
      auto constr = it->second;
      assert(n == constr->cols());
      if (constr->isEquality())
        neq += constr->rows();
      else if (constr->isInequality())
        nin += constr->rows();
      else if (constr->isBound())
        nin += n;
    }
  }
  // If necessary, resize the constraint matrices
  resize(n, neq, nin);

  int i_eq_in = 0;
  Eigen::VectorXi break_points = Eigen::VectorXi(problem.Data.size())
  for (HQPData::const_iterator cl = problemData.begin(); cl != problemData.end(); cl++) {
      for (ConstraintLevel::const_iterator it = cl->second->begin(); it != cl->second->end();
              it++) {
          auto constr = it->second;
          if (constr->isEquality()) {
              m_A.middleRows(i_eq_in, constr->rows()) = constr->matrix();
              m_bl.segment(i_eq_in, constr->rows()) = constr->vector();
              m_bu.segment(i_eq_in, constr->rows()) = constr->vector();
              m_sense.segment(i_eq_in,constr->rows()) = 5;
              i_eq_in += constr->rows();
          } else if (constr->isInequality()) {
              m_A.middleRows(i_eq_in, constr->rows()) = constr->matrix();
              m_bu.segment(i_eq_in, constr->rows()) = constr->lowerBound();
              m_bl.segment(i_eq_in, constr->rows()) = constr->upperBound();
              m_sense.segment(i_eq_in,constr->rows()) = 0;
              i_eq_in += constr->rows();
          } else if (constr->isBound()) {
              // XXX structure of simple bounds can be exploited, but only in first level
              m_A.middleRows(i_in, constr->rows()).setIdentity();
              m_bu.segment(i_in, constr->rows()) = constr->lowerBound();
              m_bl.ci_ub.segment(i_in, constr->rows()) = constr->upperBound();
              m_sense.segment(i_eq_in,constr->rows()) = 0;
              i_eq_in += constr->rows();
          }
      }
      break_points(cl->first+1) = i_eq_in;
  }
}

const HQPOutput& SolverDAQP::solve(const HQPData& problemData) {
  SolverDAQP::retrieveQPData(problemData);

  int exitflag;
  exitflag = daqp_solver.solve(); // TODO
  m_output.status ? if(exitflag < 0) HQP_STATUS_INFEASIBLE : HQP_STATUS_OPTIMAL;

  return m_output;
}

double SolverDAQP::getObjectiveValue() {
  return 0.0 // TODO
}

}  // namespace solvers
}  // namespace tsid
