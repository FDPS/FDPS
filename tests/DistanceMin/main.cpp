#include <ps_defs.hpp>

#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>

namespace {

using namespace ParticleSimulator;

struct SplitMix64 {
    uint64_t s;
    uint64_t next() {
        uint64_t z = (s += 0x9e3779b97f4a7c15ULL);
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        return z ^ (z >> 31);
    }
    double uniform(double lo, double hi) {
        return lo + (hi - lo) * (static_cast<double>(next() >> 11) * (1.0 / 9007199254740992.0));
    }
};

double ref1D(double al, double ah, double bl, double bh) {
    if (al > bh) return al - bh;
    if (bl > ah) return bl - ah;
    return 0.0;
}

bool bitEq(double a, double b) {
    uint64_t ua = 0, ub = 0;
    std::memcpy(&ua, &a, sizeof(ua));
    std::memcpy(&ub, &b, sizeof(ub));
    return ua == ub;
}

void requireBitEq(const char *label, double got, double expected) {
    if (!bitEq(got, expected)) {
        std::fprintf(stderr, "FAIL %s: got=%.17g expected=%.17g\n", label, got, expected);
        std::exit(1);
    }
}

void test1D() {
    struct Case {
        double al, ah, bl, bh;
    };
    const Case cases[] = {
        {0.0, 1.0, 0.5, 1.5},     // overlapping
        {0.0, 1.0, 1.0, 2.0},     // touching on high
        {1.0, 2.0, 0.0, 1.0},     // touching on low
        {0.0, 1.0, 4.0, 5.0},     // b > a
        {4.0, 5.0, 0.0, 1.0},     // a > b
        {-5.0, -2.0, -1.0, 3.0},  // negative coords, b > a
        {-1.0, 3.0, -5.0, -2.0},  // negative coords, a > b
        {2.0, 2.0, 2.0, 2.0},     // point == point
        {2.0, 2.0, 5.0, 5.0},     // point < point
        {5.0, 5.0, 2.0, 2.0},     // point > point
        {0.0, 10.0, 3.0, 4.0},    // containment
        {3.0, 4.0, 0.0, 10.0},    // reverse containment
    };
    for (const auto &c : cases) {
        const double expected = ref1D(c.al, c.ah, c.bl, c.bh);
        requireBitEq("GetDistanceMin1DImpl(box,box)", GetDistanceMin1DImpl(c.al, c.ah, c.bl, c.bh), expected);
    }

    const double pts[] = {-10.0, -2.0, -1.0, 0.0, 0.5, 1.0, 2.0, 10.0};
    for (double p : pts) {
        const double expected = ref1D(-1.0, 2.0, p, p);
        requireBitEq("GetDistanceMin1DImpl(box,pt)", GetDistanceMin1DImpl(-1.0, 2.0, p), expected);
    }
}

void testOrthotope2And3() {
    SplitMix64 rng{0x4644505354455354ULL};

    for (int i = 0; i < 4096; ++i) {
        const double ax0 = rng.uniform(-10.0, 10.0);
        const double ay0 = rng.uniform(-10.0, 10.0);
        const double az0 = rng.uniform(-10.0, 10.0);
        const double ax1 = ax0 + rng.uniform(0.0, 4.0);
        const double ay1 = ay0 + rng.uniform(0.0, 4.0);
        const double az1 = az0 + rng.uniform(0.0, 4.0);

        const double bx0 = rng.uniform(-10.0, 10.0);
        const double by0 = rng.uniform(-10.0, 10.0);
        const double bz0 = rng.uniform(-10.0, 10.0);
        const double bx1 = bx0 + rng.uniform(0.0, 4.0);
        const double by1 = by0 + rng.uniform(0.0, 4.0);
        const double bz1 = bz0 + rng.uniform(0.0, 4.0);

        const double px = rng.uniform(-12.0, 12.0);
        const double py = rng.uniform(-12.0, 12.0);
        const double pz = rng.uniform(-12.0, 12.0);

        const double dx = ref1D(ax0, ax1, bx0, bx1);
        const double dy = ref1D(ay0, ay1, by0, by1);
        const double dz = ref1D(az0, az1, bz0, bz1);
        const double ref_box2 = dx * dx + dy * dy;
        const double ref_box3 = (dx * dx + dy * dy) + dz * dz;

        const double pdx = ref1D(ax0, ax1, px, px);
        const double pdy = ref1D(ay0, ay1, py, py);
        const double pdz = ref1D(az0, az1, pz, pz);
        const double ref_pt2 = pdx * pdx + pdy * pdy;
        const double ref_pt3 = (pdx * pdx + pdy * pdy) + pdz * pdz;

        const Orthotope2<F64> a2(Vector2<F64>(ax0, ay0), Vector2<F64>(ax1, ay1));
        const Orthotope2<F64> b2(Vector2<F64>(bx0, by0), Vector2<F64>(bx1, by1));
        const Vector2<F64> p2(px, py);
        requireBitEq("Orthotope2::getDistanceMinSQ(box)", a2.getDistanceMinSQ(b2), ref_box2);
        requireBitEq("Orthotope2::getDistanceMinSQ(pt)", a2.getDistanceMinSQ(p2), ref_pt2);

        const Orthotope3<F64> a3(Vector3<F64>(ax0, ay0, az0), Vector3<F64>(ax1, ay1, az1));
        const Orthotope3<F64> b3(Vector3<F64>(bx0, by0, bz0), Vector3<F64>(bx1, by1, bz1));
        const Vector3<F64> p3(px, py, pz);
        requireBitEq("Orthotope3::getDistanceMinSQ(box)", a3.getDistanceMinSQ(b3), ref_box3);
        requireBitEq("Orthotope3::getDistanceMinSQ(pt)", a3.getDistanceMinSQ(p3), ref_pt3);

#ifndef PARTICLE_SIMULATOR_TWO_DIMENSION
        const F64vec len_peri(0.0, 0.0, 0.0);
        requireBitEq("GetDistanceMinSq(box,box)", GetDistanceMinSq(a3, b3), ref_box3);
        requireBitEq("GetDistanceMinSq<0>(box,box)", GetDistanceMinSq<CALC_DISTANCE_TYPE_NORMAL>(a3, b3, len_peri), ref_box3);
        requireBitEq("GetDistanceMinSq(box,pt)", GetDistanceMinSq(a3, p3), ref_pt3);
        requireBitEq("GetDistanceMinSq<0>(box,pt)", GetDistanceMinSq<CALC_DISTANCE_TYPE_NORMAL>(a3, p3, len_peri), ref_pt3);
        requireBitEq("GetDistanceMinSq(pt,box)", GetDistanceMinSq(p3, a3), ref_pt3);
        if (IsOverlapped(a3, b3) != (ref_box3 == 0.0)) {
            std::fprintf(stderr, "FAIL IsOverlapped(box,box)\n");
            std::exit(1);
        }
#else
        const F64vec len_peri(0.0, 0.0);
        requireBitEq("GetDistanceMinSq2D(box,box)", GetDistanceMinSq(a2, b2), ref_box2);
        requireBitEq("GetDistanceMinSq2D<0>(box,box)", GetDistanceMinSq<CALC_DISTANCE_TYPE_NORMAL>(a2, b2, len_peri), ref_box2);
        requireBitEq("GetDistanceMinSq2D(box,pt)", GetDistanceMinSq(a2, p2), ref_pt2);
        requireBitEq("GetDistanceMinSq2D<0>(box,pt)", GetDistanceMinSq<CALC_DISTANCE_TYPE_NORMAL>(a2, p2, len_peri), ref_pt2);
#endif
    }
}

void testSingleAxisSeparation() {
    // Ensure each axis (x, y, z) contributes independently in both directions (+ and -)
    const Orthotope3<F64> base(Vector3<F64>(0.0, 0.0, 0.0), Vector3<F64>(1.0, 1.0, 1.0));
    const Orthotope3<F64> px(Vector3<F64>(3.0, 0.0, 0.0), Vector3<F64>(4.0, 1.0, 1.0));
    const Orthotope3<F64> nx(Vector3<F64>(-4.0, 0.0, 0.0), Vector3<F64>(-2.0, 1.0, 1.0));
    const Orthotope3<F64> py(Vector3<F64>(0.0, 4.0, 0.0), Vector3<F64>(1.0, 5.0, 1.0));
    const Orthotope3<F64> ny(Vector3<F64>(0.0, -5.0, 0.0), Vector3<F64>(1.0, -3.0, 1.0));
    const Orthotope3<F64> pz(Vector3<F64>(0.0, 0.0, 5.0), Vector3<F64>(1.0, 1.0, 6.0));
    const Orthotope3<F64> nz(Vector3<F64>(0.0, 0.0, -6.0), Vector3<F64>(1.0, 1.0, -4.0));

    requireBitEq("Ort3 +x", base.getDistanceMinSQ(px), 4.0);
    requireBitEq("Ort3 -x", base.getDistanceMinSQ(nx), 4.0);
    requireBitEq("Ort3 +y", base.getDistanceMinSQ(py), 9.0);
    requireBitEq("Ort3 -y", base.getDistanceMinSQ(ny), 9.0);
    requireBitEq("Ort3 +z", base.getDistanceMinSQ(pz), 16.0);
    requireBitEq("Ort3 -z", base.getDistanceMinSQ(nz), 16.0);

    requireBitEq("Ort3 pt +x", base.getDistanceMinSQ(Vector3<F64>(3.0, 0.5, 0.5)), 4.0);
    requireBitEq("Ort3 pt -x", base.getDistanceMinSQ(Vector3<F64>(-2.0, 0.5, 0.5)), 4.0);
    requireBitEq("Ort3 pt +y", base.getDistanceMinSQ(Vector3<F64>(0.5, 4.0, 0.5)), 9.0);
    requireBitEq("Ort3 pt -y", base.getDistanceMinSQ(Vector3<F64>(0.5, -3.0, 0.5)), 9.0);
    requireBitEq("Ort3 pt +z", base.getDistanceMinSQ(Vector3<F64>(0.5, 0.5, 5.0)), 16.0);
    requireBitEq("Ort3 pt -z", base.getDistanceMinSQ(Vector3<F64>(0.5, 0.5, -4.0)), 16.0);

    const Orthotope2<F64> b2(Vector2<F64>(0.0, 0.0), Vector2<F64>(1.0, 1.0));
    requireBitEq("Ort2 +x", b2.getDistanceMinSQ(Orthotope2<F64>(Vector2<F64>(3.0, 0.0), Vector2<F64>(4.0, 1.0))), 4.0);
    requireBitEq("Ort2 -x", b2.getDistanceMinSQ(Orthotope2<F64>(Vector2<F64>(-3.0, 0.0), Vector2<F64>(-2.0, 1.0))), 4.0);
    requireBitEq("Ort2 +y", b2.getDistanceMinSQ(Orthotope2<F64>(Vector2<F64>(0.0, 4.0), Vector2<F64>(1.0, 5.0))), 9.0);
    requireBitEq("Ort2 -y", b2.getDistanceMinSQ(Orthotope2<F64>(Vector2<F64>(0.0, -4.0), Vector2<F64>(1.0, -3.0))), 9.0);
    requireBitEq("Ort2 pt +x", b2.getDistanceMinSQ(Vector2<F64>(3.0, 0.5)), 4.0);
    requireBitEq("Ort2 pt -x", b2.getDistanceMinSQ(Vector2<F64>(-2.0, 0.5)), 4.0);
    requireBitEq("Ort2 pt +y", b2.getDistanceMinSQ(Vector2<F64>(0.5, 4.0)), 9.0);
    requireBitEq("Ort2 pt -y", b2.getDistanceMinSQ(Vector2<F64>(0.5, -3.0)), 9.0);
}

}  // namespace

int main() {
    test1D();
    testSingleAxisSeparation();
    testOrthotope2And3();
    std::printf("PASS tests/DistanceMin\n");
    return 0;
}
