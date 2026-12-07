/*
 *   test_solver_kw_extension.cpp
 *
 *   KW/SF extension (kwmod.c; R. Dickinson's swmm5-kw v1.2): under KINWAVE and STEADY routing a
 *   junction may have several outlets, a directed loop may be iterated, and an adverse conduit
 *   may be reversed. All three are off unless the [OPTIONS] keywords KW_SPLIT, KW_LOOPS and
 *   KW_REVERSE or the API calls swmm_setKwOptions and swmm_setKwReverse turn them on. Off, the
 *   engine refuses these layouts as stock SWMM does (ERROR 133, 131, 115). Dynamic wave never
 *   reaches the extension.
 *
 *   The networks in data/kw_extension come from SWMMBobSWMM6/swmm5-kw (models/ and
 *   tests/regulators/). Working directory is tests/unit/legacy/engine/data.
 */

#include <gtest/gtest.h>

#include <cmath>
#include <fstream>
#include <iterator>
#include <string>

#include "openswmm_solver.h"

#define KW "kw_extension/"

namespace {

struct DeckRun {
    int err = -1;
    float flowErr = 0.0f;
    double stats[10] = {0};
};

// Runs one deck to the end and returns its error code, flow routing continuity and KW statistics.
DeckRun runDeck(const char* inp, const char* rpt, const char* out) {
    DeckRun r;
    r.err = swmm_open(inp, rpt, out);
    if (!r.err)
        r.err = swmm_start(1);
    if (!r.err) {
        double t = 0.0;
        do {
            r.err = swmm_step(&t);
        } while (!r.err && t > 0.0);
    }
    swmm_end();
    float runoffErr = 0, qualErr = 0;
    swmm_getMassBalErr(&runoffErr, &r.flowErr, &qualErr);
    swmm_getKwStats(r.stats);
    swmm_report();
    swmm_close();
    return r;
}

std::string slurp(const char* path) {
    std::ifstream f(path, std::ios::binary);
    return std::string(std::istreambuf_iterator<char>(f), std::istreambuf_iterator<char>());
}

// The extension's modes live in process-wide state, so every test starts and ends with them off.
class SolverKwExtension : public ::testing::Test {
protected:
    void SetUp() override {
        swmm_setKwOptions(0, 0);
        swmm_setKwReverse(0);
    }
    void TearDown() override {
        swmm_setKwOptions(0, 0);
        swmm_setKwReverse(0);
    }
};

} // namespace

TEST_F(SolverKwExtension, OffByDefaultRefusesASplitJunction) {
    DeckRun r = runDeck(KW "split.inp", "_kw_split_off.rpt", "_kw_split_off.out");
    EXPECT_EQ(r.err, 133);
}

TEST_F(SolverKwExtension, OffByDefaultRefusesADirectedLoop) {
    swmm_setKwOptions(1, 0); // splits allowed, loops not
    DeckRun r = runDeck(KW "loop.inp", "_kw_loop_off.rpt", "_kw_loop_off.out");
    EXPECT_EQ(r.err, 131);
}

TEST_F(SolverKwExtension, OffByDefaultRefusesAnAdverseConduit) {
    DeckRun r = runDeck(KW "adverse_backwards.inp", "_kw_adverse_off.rpt", "_kw_adverse_off.out");
    EXPECT_EQ(r.err, 115);
}

TEST_F(SolverKwExtension, KeywordSplitsTheJunction) {
    DeckRun r = runDeck(KW "split_head.inp", "_kw_split_head.rpt", "_kw_split_head.out");
    ASSERT_EQ(r.err, 0);
    EXPECT_EQ(r.stats[0], 1.0) << "one split junction";
    EXPECT_LT(r.stats[3], 1.0e-10) << "allocations hand out what arrives";
    EXPECT_LT(std::fabs(r.flowErr), 0.5f) << "routing continuity error " << r.flowErr << " %";
    EXPECT_NE(slurp("_kw_split_head.rpt").find("KW/SF extension v1.2"), std::string::npos)
        << "an extended run says so in its report";
}

TEST_F(SolverKwExtension, KeywordAndApiGiveTheSameResults) {
    DeckRun a = runDeck(KW "split_head.inp", "_kw_split_key.rpt", "_kw_split_key.out");
    swmm_setKwOptions(1, 0);
    DeckRun b = runDeck(KW "split.inp", "_kw_split_api.rpt", "_kw_split_api.out");
    ASSERT_EQ(a.err, 0);
    ASSERT_EQ(b.err, 0);
    EXPECT_EQ(slurp("_kw_split_key.out"), slurp("_kw_split_api.out"));
}

TEST_F(SolverKwExtension, FileKeywordOverridesTheApiDefault) {
    swmm_setKwOptions(1, 0); // HEAD requested before swmm_open ...
    DeckRun r = runDeck(KW "split_none.inp", "_kw_split_none.rpt", "_kw_split_none.out");
    EXPECT_EQ(r.err, 133); // ... but the file says KW_SPLIT NONE
}

TEST_F(SolverKwExtension, KeywordModesDoNotOutliveTheirRun) {
    DeckRun a = runDeck(KW "split_head.inp", "_kw_split_head2.rpt", "_kw_split_head2.out");
    ASSERT_EQ(a.err, 0);
    DeckRun b = runDeck(KW "split.inp", "_kw_split_after.rpt", "_kw_split_after.out");
    EXPECT_EQ(b.err, 133) << "a file without the keywords runs stock";
}

TEST_F(SolverKwExtension, KeywordIteratesTheLoop) {
    DeckRun r = runDeck(KW "loop_iterate.inp", "_kw_loop_iterate.rpt", "_kw_loop_iterate.out");
    ASSERT_EQ(r.err, 0);
    EXPECT_GE(r.stats[1], 1.0) << "loop-closing links";
    EXPECT_GT(r.stats[4], 0.0) << "steps iterated";
    // loop.inp gives -2.242 % here, as in swmm5-kw v1.2: KW routing round a loop, not the
    // bookkeeping (each sweep's residual is booked to the receiving node)
    EXPECT_LT(std::fabs(r.flowErr), 5.0f) << "routing continuity error " << r.flowErr << " %";
}

TEST_F(SolverKwExtension, KeywordReversesTheAdverseConduit) {
    DeckRun r = runDeck(KW "adverse_reverse.inp", "_kw_adverse_rev.rpt", "_kw_adverse_rev.out");
    ASSERT_EQ(r.err, 0);
    EXPECT_NE(slurp("_kw_adverse_rev.rpt").find("Adverse conduits reversed"), std::string::npos);
}

TEST_F(SolverKwExtension, DynamicWaveIsNeverAffected) {
    DeckRun off = runDeck(KW "split_dynwave.inp", "_kw_dw_off.rpt", "_kw_dw_off.out");
    swmm_setKwOptions(3, 1);
    swmm_setKwReverse(1);
    DeckRun on = runDeck(KW "split_dynwave.inp", "_kw_dw_on.rpt", "_kw_dw_on.out");
    ASSERT_EQ(off.err, 0);
    ASSERT_EQ(on.err, 0);
    EXPECT_EQ(slurp("_kw_dw_off.out"), slurp("_kw_dw_on.out"));
}
