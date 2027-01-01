// Unit 70 NW2. TVB-05 extended to 3D with insulating end planes. No axial symmetry
// constraint is imposed on the solve. Both generators receive the same closed annulus.
#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <cmath>
#include <complex>
#include <format>
#include <numbers>
#include <utility>
#include <vector>

#include "NiTCAD/base/constants.hpp"
#include "NiTCAD/device/device.hpp"
#include "NiTCAD/mesh/complex.hpp"
#include "NiTCAD/mesh/generate.hpp"
#include "NiTCAD/physics/insulator.hpp"
#include "NiTCAD/physics/semiconductor.hpp"
#include "NiTCAD/solve/small_signal.hpp"
#include "NiTCAD/solve/bias.hpp"

namespace {
using namespace NiTCAD;
struct Coax { double a, b, length; };  // cm
constexpr double pi = std::numbers::pi;

mesh::GeneratedMesh annulus(Coax geometry, int sides, double h, bool swept, double radius = 0, double s = 0) {
    const auto [a, b, length] = geometry;
    mesh::ExtrudedGeometry x;
    x.axis = 2;
    x.stations = {0, length};
    std::vector<mesh::Point> inner, outer, mid;
    for (int i = 0; i < sides; ++i) {
        const double t = 2 * pi * i / sides;
        inner.push_back({a * std::cos(t), a * std::sin(t), 0});
        outer.push_back({b * std::cos(t), b * std::sin(t), 0});
        mid.push_back({radius * std::cos(t), radius * std::sin(t), 0});
    }
    for (std::size_t i = 0; i < inner.size(); ++i) {
        const auto j = (i + 1) % inner.size();
        const auto& edge = radius > 0 ? mid : outer;
        x.cells.push_back({std::format("sector{}", i), {inner[i], edge[i], edge[j], inner[j]}});
        x.regions.push_back({0});
        if (radius > 0) {
            x.cells.push_back({std::format("oxide{}", i), {mid[i], outer[i], outer[j], mid[j]}});
            x.regions.push_back({1});
        }
    }
    if (swept) {
        mesh::SweptOptions o;
        o.section.max_size = h;
        o.section.interface_resolution = s;
        const int steps = static_cast<int>(std::ceil(length / h));
        for (int i = 0; i < steps; ++i) o.lines.push_back(length * i / steps);
        o.lines.push_back(length);
        auto m = mesh::generate_swept(x, o);
        INFO((m ? "" : m.error().message));
        REQUIRE(m.has_value());
        return std::move(*m);
    }
    const auto g = mesh::extrude(x);
    INFO((g ? "" : g.error().message));
    REQUIRE(g.has_value());
    mesh::MeshOptions3D options;
    options.max_size = h;
    options.interface_resolution = s;
    auto m = mesh::generate_mesh(*g, options);
    INFO((m ? "" : m.error().message));
    REQUIRE(m.has_value());
    return std::move(*m);
}

double polygon_radius(const mesh::Point& p, int sides) {
    double gauge = 0;
    for (int k = 0; k < sides; ++k) {
        const double angle = (2 * k + 1) * pi / sides;
        gauge = std::max(gauge, p[0] * std::cos(angle) + p[1] * std::sin(angle));
    }
    return gauge / std::cos(pi / sides);
}

void check_coax(Coax geometry, int sides, double h, bool swept, bool acceptance) {
    const auto [a, b, length] = geometry;
    CAPTURE(a, b, length, sides, h, swept);
    auto gm = annulus(geometry, sides, h, swept);
    const std::size_t n = gm.mesh.node_count();
    device::Contact inner{"inner", device::ContactKind::electrode, {}};
    device::Contact outer{"outer", device::ContactKind::electrode, {}};
    inner.electrode = outer.electrode = {.kind = device::GateElectrode::metal, .work_function_eV = 4.5};
    // The polygon's gauge, not radial proximity to a circle, includes facet subdivisions
    // and excludes interior nodes near a chord. No end-plane interior nodes are contacted.
    for (std::size_t i = 0; i < n; ++i) {
        const auto& p = gm.mesh.points()[i];
        const double gauge = polygon_radius(p, sides);
        if (std::abs(gauge - a) < 1e-10 * a) inner.nodes.push_back(static_cast<mesh::NodeId>(i));
        if (std::abs(gauge - b) < 1e-10 * a) outer.nodes.push_back(static_cast<mesh::NodeId>(i));
    }
    REQUIRE(inner.nodes.size() >= 2 * static_cast<std::size_t>(sides));
    REQUIRE(outer.nodes.size() >= 2 * static_cast<std::size_t>(sides));
    device::DeviceDescription dd{.mesh = std::move(gm.mesh), .temperature_K = 300,
        .regions = {{"oxide", physics::silicon_dioxide()}},
        .node_region = std::vector<device::RegionId>(n, 0),
        .donors = std::vector<double>(n), .acceptors = std::vector<double>(n),
        .contacts = {std::move(inner), std::move(outer)}};
    dd.reference_material = physics::silicon();
    const auto dev = device::Device::create(std::move(dd));
    INFO((dev ? "" : dev.error().message));
    REQUIRE(dev.has_value());
    constexpr double f = 1e6;
    const solve::SmallSignalOptions opts{.frequencies_Hz = {f}, .field_frequencies_Hz = {f}};
    const std::vector<std::vector<double>> biases{{0, 0}};
    const auto r = solve::solve_small_signal(*dev, biases, opts);
    INFO((r ? "" : r.error().message));
    REQUIRE(r.has_value());
    REQUIRE_FALSE(r->stopped.has_value());
    REQUIRE(r->points.size() == 1);
    const auto& fields = r->points.front().fields;
    const auto drive = std::ranges::find_if(fields, [](const auto& v) { return v.contact == 1; });
    REQUIRE(drive != fields.end());
    REQUIRE(drive->potential.size() == n);
    double vmax = 0;
    for (std::size_t i = 0; i < n; ++i) {
        const auto& p = dev->mesh().points()[i];
        const double exact = std::log(std::hypot(p[0], p[1]) / a) / std::log(b / a);
        const double error = std::abs(drive->potential[i] - exact);
        REQUIRE(std::isfinite(error));
        vmax = std::max(vmax, error);
    }
    const double reference = 2 * pi * base::eps0_F_per_cm * 3.9 / std::log(b / a);
    const auto y = r->admittance(0, 0, 0, 1);
    const double measured = -y.imag() / (2 * pi * f * length);
    const double relative = std::abs(measured / reference - 1);
    WARN(std::format("NW2 {} sides={} b/a={} h/a={} nodes={} maxV={:.5e} C/L={:.6e} F/cm relative={:.5e}",
                     swept ? "swept" : "poly", sides, b / a, h / a, n, vmax, measured, relative));
    CHECK(std::abs(y + r->admittance(0, 0, 1, 1)) < 1e-8 * std::abs(y));
    CHECK(measured > 0);
    if (acceptance) {
        CHECK(vmax < 0.01);
        CHECK(relative < 0.01);
    }
}
// Manufactured equilibrium in silicon. For u = psi/Vt and t = log(r/a)/log(b/a),
// Laplacian(u) = u''(t)/(r log(b/a))^2. The sine term gives zero curvature at
// both contacts, so charge neutrality there imposes the desired Dirichlet data.
double silicon_error(bool swept, int divisor) {
    constexpr Coax g{1e-5, 2e-5, 0.25e-5};
    constexpr int sides = 64;
    auto gm = annulus(g, sides, g.a / divisor, swept);
    const auto si = physics::silicon();
    const double ni = physics::intrinsic_density(si, 300);
    constexpr double vt = base::thermal_voltage(300);
    constexpr double eps = base::eps0_F_per_cm * physics::silicon_parameters.eps_r;
    const double bulk = -std::asinh(1e17 / (2 * ni));
    const double span = std::log(g.b / g.a);
    const auto n = gm.mesh.node_count();
    std::vector<double> u(n), acceptors(n);
    device::Contact inner{"inner", device::ContactKind::ohmic, {}};
    device::Contact outer{"outer", device::ContactKind::ohmic, {}};
    for (std::size_t i = 0; i < n; ++i) {
        const auto& p = gm.mesh.points()[i];
        const double r = std::hypot(p[0], p[1]);
        const double gauge = polygon_radius(p, sides);
        const bool inside = std::abs(gauge - g.a) < 1e-10 * g.a;
        const bool outside = std::abs(gauge - g.b) < 1e-10 * g.a;
        if (inside) inner.nodes.push_back(static_cast<mesh::NodeId>(i));
        if (outside) outer.nodes.push_back(static_cast<mesh::NodeId>(i));
        const double t = std::log(r / g.a) / span;
        const double wave = 0.5 * std::sin(pi * t);
        u[i] = bulk + wave;
        // Match the exact potential even on chord interiors via neutral contact doping.
        const double lap = inside || outside ? 0 : -pi * pi * wave / (r * r * span * span);
        acceptors[i] = eps * vt / base::q_C * lap - 2 * ni * std::sinh(u[i]);
        REQUIRE(acceptors[i] > 0);
    }
    REQUIRE_FALSE(inner.nodes.empty());
    REQUIRE_FALSE(outer.nodes.empty());
    const auto dev = device::Device::create({.mesh = std::move(gm.mesh), .temperature_K = 300,
        .regions = {{"silicon", si}}, .node_region = std::vector<device::RegionId>(n, 0),
        .donors = std::vector<double>(n), .acceptors = std::move(acceptors),
        .contacts = {std::move(inner), std::move(outer)}});
    INFO((dev ? "" : dev.error().message));
    REQUIRE(dev.has_value());
    solve::BiasOptions opts;
    opts.equations = solve::Equations::equilibrium_poisson;
    const auto result = solve::solve_bias(*dev, std::vector<double>{0, 0}, opts);
    INFO((result ? "" : result.error().message));
    REQUIRE(result.has_value());
    const auto& f = result->fields;
    double vmax = 0, nmax = 0, pmax = 0;
    for (std::size_t i = 0; i < n; ++i) {
        const double dv = std::abs(f.potential_V[i] - vt * u[i]);
        const double dn = std::abs(f.n_cm3[i] / (ni * std::exp(u[i])) - 1);
        const double dp = std::abs(f.p_cm3[i] / (ni * std::exp(-u[i])) - 1);
        REQUIRE(std::isfinite(dv + dn + dp));
        vmax = std::max(vmax, dv);
        nmax = std::max(nmax, dn);
        pmax = std::max(pmax, dp);
    }
    WARN(std::format("Si {} a/h={} nodes={} max V {:.5g} n {:.5g} p {:.5g}",
                     swept ? "sweep" : "poly", divisor, n, vmax, nmax, pmax));
    if (divisor == 8) {
        CHECK(vmax < 0.0002);
        CHECK(nmax < 0.01);
        CHECK(pmax < 0.01);
    }
    return vmax;
}
// In silicon u = psi/Vt = bulk + t + t^3, t = ln(r/a). Continue into
// oxide with a constant log slope chosen for continuous normal displacement.
void radial_mos(bool swept, int sides, double h, double s) {
    constexpr Coax g{5e-6, 9e-6, 2.5e-6};
    constexpr double c = 7e-6;
    CAPTURE(swept, sides, h, s);
    auto gm = annulus(g, sides, h, swept, c, s);
    const auto si = physics::silicon();
    const auto ox = physics::silicon_dioxide();
    constexpr double vt = base::thermal_voltage(300);
    const double ni = physics::intrinsic_density(si, 300);
    const double bulk = -std::asinh(1e17 / (2 * ni));
    const double tc = std::log(c / g.a);
    const double slope = si.parameters().eps_r / ox.parameters().eps_r * (1 + 3 * tc * tc);
    const auto oxide_u = [&](double r) { return bulk + tc + tc * tc * tc + slope * std::log(r / c); };
    const auto n = gm.mesh.node_count();
    std::vector<double> u(n), acceptors(n);
    device::Contact body{"body", device::ContactKind::ohmic, {}};
    device::Contact gate{"gate", device::ContactKind::electrode, {}};
    gate.electrode = {.kind = device::GateElectrode::metal,
                      .work_function_eV = physics::intrinsic_level_depth_eV(si, 300)};
    for (std::size_t i = 0; i < n; ++i) {
        const auto& p = gm.mesh.points()[i];
        const double gauge = polygon_radius(p, sides);
        const double r = std::hypot(p[0], p[1]);
        const bool inner = std::abs(gauge - g.a) < 1e-10 * g.a;
        if (inner) body.nodes.push_back(static_cast<mesh::NodeId>(i));
        if (std::abs(gauge - g.b) < 1e-10 * g.a) gate.nodes.push_back(static_cast<mesh::NodeId>(i));
        REQUIRE((gm.node_region[i] == 0) == (gauge < c));
        if (gm.node_region[i] == 0) {
            const double t = std::log(r / g.a);
            u[i] = bulk + t + t * t * t;
            const double lap = inner ? 0 : 6 * t / (r * r);
            acceptors[i] = base::eps0_F_per_cm * si.parameters().eps_r * vt / base::q_C * lap
                           - 2 * ni * std::sinh(u[i]);
            REQUIRE(acceptors[i] > 0);
        } else u[i] = oxide_u(r);
    }
    REQUIRE_FALSE(body.nodes.empty());
    REQUIRE_FALSE(gate.nodes.empty());
    const auto dev = device::Device::create({.mesh = std::move(gm.mesh), .temperature_K = 300,
        .regions = {{"silicon", si}, {"oxide", ox}},
        .node_region = std::vector<device::RegionId>(gm.node_region.begin(), gm.node_region.end()),
        .donors = std::vector<double>(n), .acceptors = std::move(acceptors),
        .contacts = {std::move(body), std::move(gate)}, .interface_certificate = gm.certificate});
    INFO((dev ? "" : dev.error().message));
    REQUIRE(dev.has_value());
    solve::BiasOptions opts;
    opts.equations = solve::Equations::equilibrium_poisson;
    const auto result = solve::solve_bias(*dev, std::vector<double>{0, vt * oxide_u(g.b)}, opts);
    INFO((result ? "" : result.error().message));
    REQUIRE(result.has_value());
    double dv = 0, dc = 0, dsi = 0;
    for (std::size_t i = 0; i < n; ++i) {
        const auto& f = result->fields;
        REQUIRE(std::isfinite(f.potential_V[i]));
        dv = std::max(dv, std::abs(f.potential_V[i] - vt * u[i]));
        if (gm.node_region[i] == 0) {
            dsi = std::max(dsi, std::abs(f.potential_V[i] - vt * u[i]));
            const double dn = std::abs(f.n_cm3[i] / (ni * std::exp(u[i])) - 1);
            const double dp = std::abs(f.p_cm3[i] / (ni * std::exp(-u[i])) - 1);
            REQUIRE(std::isfinite(dn + dp));
            dc = std::max({dc, dn, dp});
        }
    }
    const double q = 2 * pi * g.length * base::eps0_F_per_cm * ox.parameters().eps_r * vt * slope;
    REQUIRE(result->gate_charge.size() == 2);
    const double dq = result->gate_charge[1] / q - 1;
    const double chord = -vt * slope * std::log(std::cos(pi / sides));
    WARN(std::format("MOS swept={} sides={} nodes={} max V {:.5g} Si {:.5g} carriers {:.5g} charge error {:.5g} chord {:.5g}",
                     swept, sides, n, dv, dsi, dc, dq, chord));
    CHECK(dv < chord + 0.0002);
    if (sides == 32) CHECK(dsi < 0.0001);
    const double limit = sides == 32 ? 0.005 : 0.02;
    CHECK(dc < limit);
    CHECK(std::abs(dq) < limit);
}
} // namespace

TEST_CASE("Unit 70 NW3: cylindrical silicon oxide equilibrium", "[solve][coaxial3d][radial_mos]") {
    for (bool swept : {true, false}) {
        DYNAMIC_SECTION("swept=" << swept) {
            radial_mos(swept, 16, 1e-6, 2e-7);
            radial_mos(swept, 32, 1e-6, 2e-7);
            radial_mos(swept, 32, 5e-7, 1e-7);
        }
    }
}

TEST_CASE("Unit 70 NW3: radial silicon equilibrium with mobile charge", "[solve][coaxial3d][radial_si]") {
    for (bool swept : {true, false}) {
        DYNAMIC_SECTION("swept=" << swept) {
            const double coarse = silicon_error(swept, 4);
            CHECK(silicon_error(swept, 8) < coarse);
        }
    }
}

TEST_CASE("Unit 70 NW2: coaxial potential and capacitance in 3D", "[solve][coaxial3d]") {
    for (const bool swept : {true, false}) {
        DYNAMIC_SECTION("swept=" << swept) {
            constexpr Coax ref{1e-4, 2e-4, 0.25e-4};
            for (int divisor : {4, 6, 8}) check_coax(ref, 64, ref.a / divisor, swept, divisor == 8);
            for (int sides : {16, 32}) check_coax(ref, sides, ref.a / 8, swept, false);
            // A short insulated slice at the proposed device radii, still an ideal capacitor.
            constexpr Coax wire{4e-7, 5e-7, 1e-7};
            check_coax(wire, 64, wire.a / 16, swept, true);
        }
    }
}
