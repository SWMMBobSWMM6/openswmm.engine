/*
 *   test_solver_kw_storage_continuity.cpp
 *
 *   Kinematic wave lost water at a storage unit with a small plan area. updateStorageState()
 *   computed the unit's new volume with the outflow at the depth it had before the last pass of
 *   its fixed-point iteration, then moved the depth; the outlet links took the outflow at the new
 *   depth. On a unit of 43.56 ft2 the iteration does not settle, and the two outflows differed
 *   every step: one unit draining by one 4 ft pipe lost 25.04 % of its inflow at 50 cfs and
 *   17.35 % at 150 cfs (EPA SWMM 5.2.4 gives the same). The gate is 1 %.
 *
 *   Working directory is tests/unit/legacy/engine/data.
 */

#include <gtest/gtest.h>

#include <cmath>

#include "openswmm_solver.h"

#define SS "kw_small_storage/"

namespace {

float routingContinuity(const char* inp, const char* rpt, const char* out) {
    EXPECT_EQ(swmm_open(inp, rpt, out), 0);
    EXPECT_EQ(swmm_start(1), 0);
    double t = 0.0;
    int err = 0;
    do {
        err = swmm_step(&t);
    } while (!err && t > 0.0);
    swmm_end();
    float runoffErr = 0, flowErr = 100, qualErr = 0;
    swmm_getMassBalErr(&runoffErr, &flowErr, &qualErr);
    EXPECT_EQ(swmm_report(), 0);
    swmm_close();
    EXPECT_EQ(err, 0);
    return flowErr;
}

} // namespace

TEST(SolverKwStorageContinuity, SmallStorageUnitKeepsItsWaterAt50cfs) {
    float e = routingContinuity(SS "storage_small_area_50cfs.inp", "_kw_storage_50.rpt",
                                "_kw_storage_50.out");
    EXPECT_LT(std::fabs(e), 1.0f) << "routing continuity error " << e << " %";
}

TEST(SolverKwStorageContinuity, SmallStorageUnitKeepsItsWaterAt150cfs) {
    float e = routingContinuity(SS "storage_small_area_150cfs.inp", "_kw_storage_150.rpt",
                                "_kw_storage_150.out");
    EXPECT_LT(std::fabs(e), 1.0f) << "routing continuity error " << e << " %";
}
