// Unit 64 IC3: a gate-all-around wire whose gate faces are holed interface pieces (slice 1, IP2), meshed by the
// polyhedral generator, against the same device meshed by the swept generator (Unit 54; IQ3 a). A p-type silicon
// wire (1e17) along y through an HfO2 block (0.2 to 0.8 µm in x and z) in oxide, an ohmic body contact on the wire's y = 0 end, a metal gate
// (4.4 eV) on the four faces along the wire at 0.5 V: equilibrium Poisson. The potential and carrier densities are compared
// at 200 seeded points (the densities inside the silicon), as linear interpolants on each mesh. The reference's own
// discretization is measured by the swept mesh at half its sizes, for the record.
//
// IC3 remains [!shouldfail] at its original thresholds. Unit 70 records the discrepancy after refinement.
// Neither discrete solution is an established continuum reference.

#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <format>
#include <limits>
#include <random>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include "NiTCAD/base/constants.hpp"
#include "NiTCAD/device/device.hpp"
#include "NiTCAD/mesh/complex.hpp"
#include "NiTCAD/mesh/generate.hpp"
#include "NiTCAD/mesh/mesh.hpp"
#include "NiTCAD/physics/insulator.hpp"
#include "NiTCAD/physics/semiconductor.hpp"
#include "NiTCAD/solve/bias.hpp"

using namespace NiTCAD;

namespace {

constexpr double um = 1e-4;
constexpr double gate_V = 0.5;

// Regions: 0 oxide, 1 silicon, 2 HfO2.
std::vector<device::Region> regions(double block_eps = 22.0) {
    physics::InsulatorParameters hfo2 = physics::silicon_dioxide_parameters;
    hfo2.eps_r = block_eps;
    return {{"oxide", physics::silicon_dioxide()}, {"silicon", physics::silicon()}, {"hfo2", *physics::Insulator::create(hfo2)}};
}

mesh::PatchBox body_box() { return {"body", {0.4 * um, 0, 0.4 * um}, {0.6 * um, 0, 0.6 * um}}; }
mesh::PatchBox far_box() { return {"far", {0.4 * um, 2 * um, 0.4 * um}, {0.6 * um, 2 * um, 0.6 * um}}; }  // the wire's other end, no contact
// The gate: the four faces along the wire (x = 0, x = 1, z = 0, z = 1), four boxes of one name; the end faces carry
// no contact but the body, so no contact edge lies near the wire.
std::vector<mesh::PatchBox> patches() {
    return {body_box(), far_box(), {"gate", {0, 0, 0}, {0, 2 * um, 1 * um}}, {"gate", {1 * um, 0, 0}, {1 * um, 2 * um, 1 * um}},
            {"gate", {0, 0, 0}, {1 * um, 2 * um, 0}}, {"gate", {0, 0, 1 * um}, {1 * um, 2 * um, 1 * um}}};
}

mesh::LayeredSolid box3(double x0, double x1, double y0, double y1, double z0, double z1, std::int32_t region) {
    mesh::LayeredSolid s;
    s.kind = mesh::LayeredSolid::Kind::box;
    s.lo = {x0 * um, y0 * um, z0 * um};
    s.hi = {x1 * um, y1 * um, z1 * um};
    s.region = region;
    return s;
}

mesh::GeneratedMesh polyhedral(double h, double s, bool with_block = true, bool sleeve = false) {
    mesh::LayeredGeometry3D g{.lo = {0, 0, 0}, .hi = {1 * um, 2 * um, 1 * um}, .background = 0, .solids = {}, .patches = {}};
    if (with_block) g.solids.push_back(box3(0.2, 0.8, sleeve ? 0 : 0.5, sleeve ? 2 : 1.5, 0.2, 0.8, 2));
    g.solids.push_back(box3(0.4, 0.6, 0, 2, 0.4, 0.6, 1));
    g.patches = patches();
    const auto c = mesh::layered_partition3d(g);
    REQUIRE(c.has_value());
    mesh::MeshOptions3D o;
    o.max_size = h * um;
    o.interface_resolution = s * um;
    auto m = mesh::generate_mesh(*c, o);
    INFO((m.has_value() ? std::string() : m.error().message));
    REQUIRE(m.has_value());
    return std::move(*m);
}

// The same device as an extrusion along y, sections at the block's faces. The cross-section in (u, v) = (z, x): the
// wire's square, and two rings of four trapezoids (the block's, the oxide's) cut along the diagonals, so every
// internal edge joins two corners (the 2D generator's P4 failed where a grid's internal edges ended on an interface).
enum class Section { plain, block, sleeve };
mesh::GeneratedMesh swept(double h, double s, Section section = Section::block, bool match_axial_lines = false) {
    const bool with_block = section == Section::block;
    mesh::ExtrudedGeometry x;
    x.axis = 1;
    x.stations = {0, 0.5 * um, 1.5 * um, 2 * um};
    const auto P = [](double z, double xx) { return mesh::Point{z * um, xx * um, 0.0}; };
    x.cells.push_back({"wire", {P(0.4, 0.4), P(0.6, 0.4), P(0.6, 0.6), P(0.4, 0.6)}});
    if (!with_block) x.stations = {0, 2 * um};
    x.regions.emplace_back(x.stations.size() - 1, 1);
    for (const auto& [a, b, block] : {std::tuple{0.2, 0.4, true}, std::tuple{0.0, section == Section::plain ? 0.4 : 0.2, false}}) {
        if (block && section == Section::plain) continue;
        const std::array<mesh::Point, 4> o{P(a, a), P(1 - a, a), P(1 - a, 1 - a), P(a, 1 - a)};
        const std::array<mesh::Point, 4> i{P(b, b), P(1 - b, b), P(1 - b, 1 - b), P(b, 1 - b)};
        for (std::size_t k = 0; k < 4; ++k) {
            x.cells.push_back({std::format("{}{}", block ? "block" : "oxide", k), {o[k], o[(k + 1) % 4], i[(k + 1) % 4], i[k]}});
            x.regions.emplace_back(x.stations.size() - 1, 0);
            if (block) x.regions.back()[with_block ? 1 : 0] = 2;
        }
    }
    x.patches = patches();
    mesh::SweptOptions o;
    o.section.max_size = h * um;
    o.section.interface_resolution = s * um;
    // Lines at most h apart, those within s of the gate's faces left to the straddles there (+- s / 2).
    const int n = static_cast<int>(std::ceil(2.0 / h));
    for (int k = 0; k <= n; ++k) {
        const double y = 2.0 * k / n;
        if ((!with_block && !match_axial_lines) || (std::abs(y - 0.5) > s && std::abs(y - 1.5) > s)) o.lines.push_back(y * um);
    }
    if (with_block) o.straddles = {{0.5 * um, s * um}, {1.5 * um, s * um}};
    else if (match_axial_lines) {
        for (double y : {0.5 * um, 1.5 * um}) {
            o.lines.push_back(y - 0.5 * (s * um));
            o.lines.push_back(y + 0.5 * (s * um));
        }
        std::ranges::sort(o.lines);
    }
    auto m = mesh::generate_swept(x, o);
    INFO((m.has_value() ? std::string() : m.error().message));
    REQUIRE(m.has_value());
    return std::move(*m);
}

struct Solved {
    mesh::GeneratedMesh mesh;
    std::vector<double> psi, n, p;
    double last_residual, gate_charge;
};

// The contact nodes per face, for the record (x0, x1, z0, z1, y0, y1, inside).
std::string contact_faces(const mesh::GeneratedMesh& m, const char* name) {
    const auto* b = m.mesh.find_boundary(name);
    std::array<int, 7> c{};
    for (const auto v : b->nodes) {
        const mesh::Point& p = m.mesh.points()[static_cast<std::size_t>(v)];
        const int k = p[0] == 0 ? 0 : p[0] == 1 * um ? 1 : p[2] == 0 ? 2 : p[2] == 1 * um ? 3 : p[1] == 0 ? 4 : p[1] == 2 * um ? 5 : 6;
        ++c[static_cast<std::size_t>(k)];
    }
    return std::format("{} {}: {} {} {} {} {} {} {}", name, b->nodes.size(), c[0], c[1], c[2], c[3], c[4], c[5], c[6]);
}

Solved solve_device(mesh::GeneratedMesh m, bool with_block = true, double block_eps = 22.0, bool both_ends = false) {
    const std::size_t nn = m.mesh.node_count();
    std::vector<device::RegionId> region(m.node_region.begin(), m.node_region.end());
    std::vector<double> acceptors(nn, 0.0);
    for (std::size_t i = 0; i < nn; ++i) {
        if (region[i] == 1) acceptors[i] = 1e17;
    }
    const auto* body = m.mesh.find_boundary("body");
    const auto* gate = m.mesh.find_boundary("gate");
    REQUIRE(body != nullptr);
    REQUIRE(gate != nullptr);
    auto body_nodes = body->nodes;
    if (both_ends) {
        const auto* far = m.mesh.find_boundary("far");
        REQUIRE(far != nullptr);
        body_nodes.insert(body_nodes.end(), far->nodes.begin(), far->nodes.end());
        std::ranges::sort(body_nodes);
    }
    device::Contact gc{"gate", device::ContactKind::electrode, gate->nodes};
    gc.electrode = {.kind = device::GateElectrode::metal, .work_function_eV = 4.4};
    auto materials = regions(block_eps);
    if (!with_block) materials.pop_back();
    auto d = device::Device::create({.mesh = m.mesh,
                                     .temperature_K = 300.0,
                                     .regions = std::move(materials),
                                     .node_region = std::move(region),
                                     .donors = std::vector<double>(nn, 0.0),
                                     .acceptors = std::move(acceptors),
                                     .contacts = {{"body", device::ContactKind::ohmic, std::move(body_nodes)}, std::move(gc)},
                                     .interface_certificate = m.certificate});
    INFO((d.has_value() ? std::string() : d.error().message));
    REQUIRE(d.has_value());
    solve::BiasOptions o;
    o.equations = solve::Equations::equilibrium_poisson;
    const auto r = solve::solve_bias(*d, std::vector<double>{0.0, gate_V}, o);
    INFO((r.has_value() ? std::string() : r.error().message));
    REQUIRE(r.has_value());
    REQUIRE_FALSE(r->convergence.iterations.empty());
    REQUIRE(r->gate_charge.size() == 2);
    return {std::move(m), r->fields.potential_V, r->fields.n_cm3, r->fields.p_cm3,
            r->convergence.iterations.back().residual, r->gate_charge[1]};
}

// The tetrahedron holding x and its barycentric weights (the best by the smallest weight: on a face to rounding).
struct Hit {
    std::array<std::size_t, 4> v{};
    std::array<double, 4> w{};
};

Hit locate(const mesh::SimplexMesh& sm, const mesh::Point& x) {
    Hit best;
    double score = -std::numeric_limits<double>::infinity();
    const auto& P = sm.points;
    for (std::size_t t = 0; 4 * t < sm.cells.size(); ++t) {
        std::array<std::size_t, 4> v{};
        for (std::size_t k = 0; k < 4; ++k) v[k] = static_cast<std::size_t>(sm.cells[4 * t + k]);
        bool far = false;
        for (std::size_t c = 0; c < 3 && !far; ++c) {
            const double lo = std::min({P[v[0]][c], P[v[1]][c], P[v[2]][c], P[v[3]][c]});
            const double hi = std::max({P[v[0]][c], P[v[1]][c], P[v[2]][c], P[v[3]][c]});
            far = x[c] < lo - 1e-12 || x[c] > hi + 1e-12;
        }
        if (far) continue;
        const auto det3 = [](const mesh::Point& a, const mesh::Point& b, const mesh::Point& c) {
            return a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0]) + a[2] * (b[0] * c[1] - b[1] * c[0]);
        };
        const auto sub = [](const mesh::Point& a, const mesh::Point& b) { return mesh::Point{a[0] - b[0], a[1] - b[1], a[2] - b[2]}; };
        const mesh::Point e1 = sub(P[v[1]], P[v[0]]), e2 = sub(P[v[2]], P[v[0]]), e3 = sub(P[v[3]], P[v[0]]), r = sub(x, P[v[0]]);
        const double D = det3(e1, e2, e3);
        const double w1 = det3(r, e2, e3) / D, w2 = det3(e1, r, e3) / D, w3 = det3(e1, e2, r) / D;
        const std::array<double, 4> w{1.0 - w1 - w2 - w3, w1, w2, w3};
        const double m = std::min({w[0], w[1], w[2], w[3]});
        if (m > score) {
            score = m;
            best = {v, w};
            if (m >= 0.0) break;
        }
    }
    REQUIRE(score >= -1e-9);
    return best;
}

double at(const Hit& h, const std::vector<double>& f) {
    double s = 0.0;
    for (std::size_t k = 0; k < 4; ++k) s += h.w[k] * f[h.v[k]];
    return s;
}

bool all_silicon(const Hit& h, const mesh::GeneratedMesh& m) {
    return std::ranges::all_of(h.v, [&](std::size_t v) { return m.node_region[v] == 1; });
}

struct Differences {
    double psi = 0.0;  // max |d psi| / (|psi_ref| + 1e-3 V): <= 1e-6 iff |d psi| <= 1e-6 |psi_ref| + 1e-9 V (IC3)
    double psi_abs = 0.0, psi_range = 0.0;  // max |d psi| [V]; max |psi_ref| [V]
    double psi_rms = 0.0;                   // root mean square |d psi| [V]
    mesh::Point worst_at{};                 // where |d psi| is largest [cm]
    double worst_min_weight = 1.0;  // the smallest barycentric weight found (< 0: a point off both meshes to rounding)
    double n = 0.0, p = 0.0;  // max relative
    int density_points = 0;
};

// Points with y in [y0, y1] µm.
template<class Visitor>
void visit_samples(int count, double y0, double y1, Visitor visit) {
    std::mt19937 rng(64);
    std::uniform_real_distribution<double> U(0.0, 1.0);
    for (int k = 0; k < count; ++k) {
        // Half the points in the wire's box (where the densities live), half anywhere.
        const mesh::Point x = k % 2 == 0 ? mesh::Point{(0.4 + 0.2 * U(rng)) * um, (y0 + (y1 - y0) * U(rng)) * um, (0.4 + 0.2 * U(rng)) * um}
                                         : mesh::Point{U(rng) * um, (y0 + (y1 - y0) * U(rng)) * um, U(rng) * um};
        visit(x);
    }
}

Differences compare(const Solved& a, const Solved& ref, int count, double y0 = 0.0, double y1 = 2.0) {
    Differences d;
    visit_samples(count, y0, y1, [&](const mesh::Point& x) {
        const Hit ha = locate(a.mesh.simplices, x), hr = locate(ref.mesh.simplices, x);
        const double pa = at(ha, a.psi), pr = at(hr, ref.psi);
        d.psi = std::max(d.psi, std::abs(pa - pr) / (std::abs(pr) + 1e-3));
        if (std::abs(pa - pr) > d.psi_abs) d.worst_at = x;
        d.psi_abs = std::max(d.psi_abs, std::abs(pa - pr));
        d.psi_rms += (pa - pr) * (pa - pr) / count;
        d.psi_range = std::max(d.psi_range, std::abs(pr));
        d.worst_min_weight = std::min({d.worst_min_weight, *std::ranges::min_element(ha.w), *std::ranges::min_element(hr.w)});
        if (all_silicon(ha, a.mesh) && all_silicon(hr, ref.mesh)) {
            ++d.density_points;
            d.n = std::max(d.n, std::abs(at(ha, a.n) - at(hr, ref.n)) / std::abs(at(hr, ref.n)));
            d.p = std::max(d.p, std::abs(at(ha, a.p) - at(hr, ref.p)) / std::abs(at(hr, ref.p)));
        }
    });
    d.psi_rms = std::sqrt(d.psi_rms);
    return d;
}

std::string line(const char* what, const Differences& d) {
    return std::format("IC3 {}: psi {:.3e} (max {:.3e} V at ({:.3f}, {:.3f}, {:.3f}) um, rms {:.3e} V), n {:.3e}, p {:.3e} ({} density points)",
                       what, d.psi, d.psi_abs, d.worst_at[0] / um, d.worst_at[1] / um, d.worst_at[2] / um, d.psi_rms, d.n, d.p, d.density_points);
}

}  // namespace

TEST_CASE("Unit 70 NW1: wire geometry and potential with and without the dielectric block", "[.nw1][solve]") {
    for (const bool block : {false, true}) {
        CAPTURE(block);
        for (const double scale : {1.0, 0.5}) {
            CAPTURE(scale);
            const double h = 0.15 * scale, s = 0.02 * scale;
            const auto a = solve_device(polyhedral(h, s, block), block);
            const auto b = solve_device(swept(h, s, block ? Section::block : Section::plain), block);
            for (const auto* run : {&a, &b}) {
                const auto& m = run->mesh;
                REQUIRE(m.mesh.node_count() == m.simplices.points.size());
                REQUIRE(std::ranges::equal(m.mesh.points(), m.simplices.points));
                std::array<double, 3> volume{};
                std::size_t wrong = 0;
                for (std::size_t i = 0; i < m.mesh.node_count(); ++i) {
                    const auto& p = m.mesh.points()[i];
                    const auto inside = [&](std::size_t axis, double lo, double hi) {
                        return p[axis] > lo * um && p[axis] < hi * um;
                    };
                    const bool core = inside(0, 0.4, 0.6) && inside(2, 0.4, 0.6);
                    const bool high_k = block && inside(0, 0.2, 0.8) && inside(2, 0.2, 0.8) && inside(1, 0.5, 1.5);
                    const int id = m.node_region[i];
                    if (id != (core ? 1 : high_k ? 2 : 0)) ++wrong;
                    volume.at(static_cast<std::size_t>(id)) += m.mesh.volumes()[i] / (um * um * um);
                }
                CHECK(wrong == 0);
                const auto area = [&](const char* name) {
                    const auto* patch = m.mesh.find_boundary(name);
                    REQUIRE(patch != nullptr);
                    double sum = 0.0;
                    for (const double v : patch->areas) sum += v;
                    return sum / (um * um);
                };
                const double gate = area("gate"), body = area("body");
                WARN(std::format("NW1 block={} scale={} {} nodes={} Si={} HfO2={} um3 gate={} body={} um2",
                                 block, scale, run == &a ? "poly" : "swept", m.mesh.node_count(), volume[1], volume[2], gate, body));
                CHECK(std::abs(volume[0] + volume[1] + volume[2] - 2.0) < 1e-10);
                CHECK(std::abs(gate - 8.0) < 1e-9);
                CHECK(std::abs(body - 0.04) < 1e-9);
                WARN(std::format("NW1 last Newton residual={:.4e} gate charge={:.6e} C", run->last_residual, run->gate_charge));
                CHECK(std::isfinite(run->last_residual));
                CHECK(std::isfinite(run->gate_charge));
            }
            for (const char* name : {"gate", "body"}) {
                const auto potential = [&](const Solved& run) {
                    const auto& nodes = run.mesh.mesh.find_boundary(name)->nodes;
                    REQUIRE_FALSE(nodes.empty());
                    const double value = run.psi.at(static_cast<std::size_t>(nodes.front()));
                    for (const auto v : nodes) CHECK(std::abs(run.psi.at(static_cast<std::size_t>(v)) - value) < 1e-10);
                    return value;
                };
                CAPTURE(name);
                const double va = potential(a), vb = potential(b);
                CHECK(std::abs(va - vb) < 1e-10);
            }
            const auto d = compare(a, b, 200);
            REQUIRE(d.density_points > 0);
            CHECK(std::isfinite(d.psi_rms));
            CHECK(std::isfinite(d.n));
            CHECK(std::isfinite(d.p));
            WARN(line(block ? "NW1 block" : "NW1 plain", d));
        }
    }
}

namespace {
// A homogeneous dielectric and psi=x,y,z in turn. At each interior box the sum of the
// signed projected face areas should vanish, independently of the material labels.
void check_uniform_field(const mesh::Mesh& m) {
    const auto points = m.points();
    std::vector<mesh::Point> balance(points.size());
    std::vector<double> area(points.size());
    for (const auto& e : m.edges()) {
        const auto i = static_cast<std::size_t>(e.first), j = static_cast<std::size_t>(e.second);
        area[i] += e.coupling_area;
        area[j] += e.coupling_area;
        for (std::size_t k = 0; k < 3; ++k) {
            const double flux = (points[i][k] - points[j][k]) * e.coupling_area / e.length;
            balance[i][k] += flux;
            balance[j][k] -= flux;
        }
    }
    double worst = 0;
    std::size_t interior = 0;
    for (std::size_t i = 0; i < points.size(); ++i) {
        const auto& p = points[i];
        if (std::min({p[0], um - p[0], p[1], 2 * um - p[1], p[2], um - p[2]}) <= 1e-12 * um) continue;
        ++interior;
        REQUIRE(area[i] > 0);
        for (double f : balance[i]) worst = std::max(worst, std::abs(f) / area[i]);
    }
    REQUIRE(interior > 0);
    WARN(std::format("NW1 uniform field: {} interior nodes, max relative imbalance {:.3e}", interior, worst));
    CHECK(worst < 1e-9);
}

// Independent sum over oriented dual faces, in C. Positive into silicon and into the block from oxide.
// Bin a bevel by its largest normal component. The total includes each face exactly once.
void audit_flux(const Solved& run, double block_eps) {
    const auto& m = run.mesh;
    const std::array eps{physics::silicon_dioxide_parameters.eps_r, physics::silicon().parameters().eps_r, block_eps};
    std::array<double, 6> outer{}, core{}, direct{};
    for (const auto& e : m.mesh.edges()) {
        auto i = static_cast<std::size_t>(e.first), j = static_cast<std::size_t>(e.second);
        if (m.node_region[i] == m.node_region[j]) continue;
        if (m.node_region[i] == 1 || m.node_region[j] == 0) std::swap(i, j);
        const auto a = static_cast<std::size_t>(m.node_region[i]), b = static_cast<std::size_t>(m.node_region[j]);
        const double perm = 2 * eps[a] * eps[b] / (eps[a] + eps[b]);
        const double q = base::eps0_F_per_cm * perm * e.coupling_area / e.length * (run.psi[i] - run.psi[j]);
        const auto& p = m.mesh.points()[i];
        const auto& r = m.mesh.points()[j];
        std::size_t k = 0;
        for (std::size_t axis = 1; axis < 3; ++axis)
            if (std::abs(p[axis] - r[axis]) > std::abs(p[k] - r[k])) k = axis;
        auto& faces = b == 2 ? outer : a == 2 ? core : direct;
        faces[2 * k + (p[k] > r[k] ? 1 : 0)] += q;
    }
    const auto sum = [](const char* label, const std::array<double, 6>& f) {
        double total = 0;
        for (double v : f) total += v;
        WARN(std::format("{} C +x -x +y -y +z -z: {:.4e} {:.4e} {:.4e} {:.4e} {:.4e} {:.4e} total {:.6e}",
                         label, f[0], f[1], f[2], f[3], f[4], f[5], total));
        return total;
    };
    const double incoming = sum("oxide to block", outer);
    const double outgoing = sum("block to Si", core);
    const double bypass = sum("oxide to Si", direct);
    REQUIRE(run.gate_charge > 0.0);
    CHECK(std::abs(incoming - outgoing) < 1e-7 * run.gate_charge);
    CHECK(std::abs(outgoing + bypass - run.gate_charge) < 1e-7 * run.gate_charge);
}
}  // namespace

TEST_CASE("Unit 70 NW1: fixed mesh dielectric control and displacement balance", "[.nw1_flux][solve]") {
    for (const double scale : {1.0, 0.5}) {
        const auto p = polyhedral(0.15 * scale, 0.02 * scale);
        const auto s = swept(0.15 * scale, 0.02 * scale);
        check_uniform_field(p.mesh);
        check_uniform_field(s.mesh);
        for (const double eps : {physics::silicon_dioxide_parameters.eps_r, 22.0}) {
            CAPTURE(scale, eps);
            const auto a = solve_device(p, true, eps);
            const auto b = solve_device(s, true, eps);
            WARN(std::format("scale={} eps={} gate C poly={:.6e} swept={:.6e}", scale, eps, a.gate_charge, b.gate_charge));
            audit_flux(a, eps);
            audit_flux(b, eps);
            WARN(line("fixed mesh", compare(a, b, 200)));
        }
    }
}

TEST_CASE("Unit 70 NW1: separate axial spacing from cross-section changes", "[.nw1_axis][solve]") {
    for (const double scale : {1.0, 0.5}) {
        const double h = 0.15 * scale, s = 0.02 * scale;
        const auto plain = solve_device(swept(h, s, Section::plain), false);
        const auto axial = solve_device(swept(h, s, Section::plain, true), false);
        const auto ring = solve_device(swept(h, s), true, physics::silicon_dioxide_parameters.eps_r);
        REQUIRE(plain.mesh.section->points == axial.mesh.section->points);
        REQUIRE(plain.mesh.section->cells == axial.mesh.section->cells);
        const auto lines = [](const Solved& r) {
            std::vector<double> y;
            for (const auto& p : r.mesh.mesh.points())
                if (y.empty() || y.back() != p[1]) y.push_back(p[1]);
            return y;
        };
        REQUIRE(lines(axial) == lines(ring));
        WARN(std::format("scale={} gate C plain={:.6e} axial={:.6e} ring={:.6e}", scale,
                         plain.gate_charge, axial.gate_charge, ring.gate_charge));
        WARN(line("axial only", compare(axial, plain, 200)));
        const auto d = compare(ring, axial, 200);
        WARN(line("section only", d));
        for (const auto* run : {&axial, &ring}) {
            const auto& sm = run->mesh.simplices;
            const Hit hit = locate(sm, d.worst_at);
            double local = 0, longest = 0;
            const auto span = [&](std::size_t i, std::size_t j) {
                return std::hypot(sm.points[i][0] - sm.points[j][0], sm.points[i][2] - sm.points[j][2]) / um;
            };
            for (auto i : hit.v) {
                for (auto j : hit.v) local = std::max(local, span(i, j));
            }
            for (std::size_t t = 0; t < sm.cells.size(); t += 4)
                for (std::size_t i = 0; i < 4; ++i)
                    for (std::size_t j = 0; j < i; ++j)
                        longest = std::max(longest, span(static_cast<std::size_t>(sm.cells[t + i]),
                                                        static_cast<std::size_t>(sm.cells[t + j])));
            // This fixture has room outside the bands to meet the section's circumradius
            // target h/sqrt(3). A skipped triangle across the oxide ring violates it.
            CHECK(longest <= 2.0 * h / std::sqrt(3.0));
            WARN(std::format("{} section {} nodes, longest projected edge {:.5f} um, local {:.5f} um, psi {:.6f} V",
                             run == &ring ? "ring" : "plain", run->mesh.section->points.size(), longest, local, at(hit, run->psi)));
        }
    }
}

TEST_CASE("Unit 70 NW1: full length equal-permittivity sleeve without axial seams", "[.nw1_sleeve][solve]") {
    const double h = 0.075, s = 0.01;
    const auto plain = solve_device(swept(h, s, Section::plain), false);
    const auto sleeve = solve_device(swept(h, s, Section::sleeve), true, physics::silicon_dioxide_parameters.eps_r);
    WARN(std::format("section nodes plain={} sleeve={} gate C plain={:.6e} sleeve={:.6e}",
                     plain.mesh.section->points.size(), sleeve.mesh.section->points.size(), plain.gate_charge, sleeve.gate_charge));
    WARN(line("equal oxide sleeve", compare(sleeve, plain, 200)));
}

TEST_CASE("Unit 70 NW3: finite block and grounded end controls", "[.nw3_ends][solve]") {
    constexpr double h = 0.15, s = 0.02;
    for (bool sleeve : {false, true}) {
        const auto poly = polyhedral(h, s, true, sleeve);
        const auto sweep = swept(h, s, sleeve ? Section::sleeve : Section::block);
        // Same smooth field at every node, no solve. A linear patch must
        // reproduce to roundoff. A curved patch measures interpolation alone.
        const auto patch = [](const mesh::GeneratedMesh& m, bool quadratic) {
            std::vector<double> values;
            for (const auto& p : m.simplices.points) {
                const double x = p[0] / um - 0.5, z = p[2] / um - 0.5;
                values.push_back(0.25 + (quadratic ? x * x + z * z : x + z));
            }
            return values;
        };
        for (bool quadratic : {false, true}) {
            const auto av = patch(poly, quadratic), bv = patch(sweep, quadratic);
            double gap = 0;
            visit_samples(200, 0, 2, [&](const mesh::Point& p) {
                const double a = at(locate(poly.simplices, p), av);
                const double b = at(locate(sweep.simplices, p), bv);
                gap = std::max(gap, std::abs(a - b));
            });
            if (!quadratic) CHECK(gap < 1e-12);
            WARN(std::format("sleeve={} quadratic={} maximum interpolation gap {:.6g} V", sleeve, quadratic, gap));
        }
        for (bool both : {false, true}) {
            const auto a = solve_device(poly, true, 22, both);
            const auto b = solve_device(sweep, true, 22, both);
            WARN(std::format("sleeve={} both={} {}", sleeve, both, line("full", compare(a, b, 200))));
            WARN(std::format("sleeve={} both={} {}", sleeve, both, line("middle", compare(a, b, 200, 0.7, 1.3))));
        }
    }
}

TEST_CASE("Unit 70 NW3: separate wire potential transfer and nodal differences", "[.nw3][solve]") {
    for (double h : {0.15, 0.075}) {
        const double s = h == 0.15 ? 0.02 : 0.01;
        const auto poly = solve_device(polyhedral(h, s));
        const auto sweep = solve_device(swept(h, s));
        for (const auto* target : {&poly, &sweep}) {
            const auto& source = target == &poly ? sweep : poly;
            const auto& sm = target->mesh.simplices;
            std::vector<double> transfer(sm.points.size(), std::numeric_limits<double>::quiet_NaN());
            double interpolation = 0, nodal = 0, total = 0;
            visit_samples(200, 0, 2, [&](const mesh::Point& x) {
                const auto hit = locate(sm, x);
                for (auto v : hit.v) {
                    if (std::isnan(transfer[v]))
                        transfer[v] = at(locate(source.mesh.simplices, sm.points[v]), source.psi);
                }
                const double a = at(hit, target->psi), b = at(hit, transfer);
                const double c = at(locate(source.mesh.simplices, x), source.psi);
                interpolation += (b - c) * (b - c);
                nodal += (a - b) * (a - b);
                total += (a - c) * (a - c);
            });
            const auto rms = [](double sum) { return std::sqrt(sum / 200); };
            CHECK(std::abs(rms(total) - compare(*target, source, 200).psi_rms) < 1e-12);
            WARN(std::format("h={} target={} RMS V transfer {:.6g}, nodal {:.6g}, total {:.6g}",
                             h, target == &poly ? "poly" : "sweep", rms(interpolation), rms(nodal), rms(total)));
        }
    }
}

TEST_CASE("interface pieces accuracy: a holed gate face's wire against its swept mesh (Unit 64 IC3, recorded)",
          "[.interface_pieces_accuracy][solve][!shouldfail]") {
    const double h = 0.15, s = 0.02;
    const Solved holed = solve_device(polyhedral(h, s));
    const Solved ref = solve_device(swept(h, s));
    const Solved fine = solve_device(swept(h / 2, s / 2));
    const Solved holed2 = solve_device(polyhedral(h / 2, s / 2));
    const Differences d = compare(holed, ref, 200);
    for (const Solved* x : {&holed, &ref}) WARN(std::format("IC3 contacts {} / {}", contact_faces(x->mesh, "gate"), contact_faces(x->mesh, "body")));
    WARN(std::format("IC3: nodes holed {}, holed at h/2 {}, swept {}, swept at h/2 {}; psi up to {:.3e} V", holed.mesh.mesh.node_count(),
                     holed2.mesh.mesh.node_count(), ref.mesh.mesh.node_count(), fine.mesh.mesh.node_count(), d.psi_range));
    WARN(line("holed vs swept", d));
    WARN(line("swept vs swept at h/2", compare(ref, fine, 200)));
    WARN(line("holed vs swept at h/2", compare(holed, fine, 200)));
    WARN(line("holed at h/2 vs swept at h/2", compare(holed2, fine, 200)));
    WARN(line("holed vs holed at h/2", compare(holed, holed2, 200)));
    // Away from the wire's ends (the body contact's edge is singular): y in [0.3, 1.7] µm, the holed faces at 0.5 and 1.5.
    for (const mesh::Point& q : {mesh::Point{0.5 * um, 1.0 * um, 0.5 * um}, mesh::Point{0.5 * um, 0.3 * um, 0.5 * um}, mesh::Point{0.681 * um, 0.364 * um, 0.647 * um}, mesh::Point{0.3 * um, 1.0 * um, 0.5 * um}, mesh::Point{0.1 * um, 1.0 * um, 0.5 * um}}) {
        WARN(std::format("IC3 probe ({:.3f}, {:.3f}, {:.3f}): holed {:.6f} V, h/2 {:.6f}; swept {:.6f}, h/2 {:.6f}", q[0] / um, q[1] / um, q[2] / um, at(locate(holed.mesh.simplices, q), holed.psi), at(locate(holed2.mesh.simplices, q), holed2.psi), at(locate(ref.mesh.simplices, q), ref.psi), at(locate(fine.mesh.simplices, q), fine.psi)));
    }
    WARN(line("mid: holed vs swept", compare(holed, ref, 200, 0.3, 1.7)));
    WARN(line("mid: swept vs swept at h/2", compare(ref, fine, 200, 0.3, 1.7)));
    WARN(line("mid: holed vs holed at h/2", compare(holed, holed2, 200, 0.3, 1.7)));
    WARN(line("mid: holed at h/2 vs swept at h/2", compare(holed2, fine, 200, 0.3, 1.7)));
    CHECK(d.psi <= 1e-6);
    CHECK(d.n <= 1e-6);
    CHECK(d.p <= 1e-6);
}

namespace {

// Unit 64 slice 3 (IP4): SD6's FinFET on a dyadic grid (units of 2^-14 cm times k; tests/mesh/interface_pieces_test.cpp
// dyadic_fin): at k = 1 the gate's bottom cuts the slanted walls exactly coplanar, at k = 1 - 1e-9 it folds them.
// Body contact on z = 0, gate contact on z = 1. IC3 is missed (DECISIONS.md Unit 64, slice 3): the generator places nodes
// differently under any ulp-level change of the layout, folded or not (the uncrossed FinFET under the same scaling
// moves as much), so the two meshes differ and their solutions agree only to discretization. [!shouldfail], 1e-6 kept.
mesh::GeneratedMesh dyadic_finfet(double k, bool crossed) {
    const double u = std::ldexp(1.0, -14) * k;
    const auto B = [&](double x0, double x1, double y0, double y1, double z0, double z1, std::int32_t r) {
        mesh::LayeredSolid s;
        s.kind = mesh::LayeredSolid::Kind::box;
        s.lo = {x0 * u, y0 * u, z0 * u};
        s.hi = {x1 * u, y1 * u, z1 * u};
        s.region = r;
        return s;
    };
    mesh::LayeredGeometry3D g{.lo = {0, 0, 0}, .hi = {1 * u, 2 * u, 1 * u}, .background = 0, .solids = {}, .patches = {}};
    g.solids.push_back(B(0, 1, 0, 2, 0, 0.3125, 1));
    g.solids.push_back(B(0, 1, 0.5, 1.5, crossed ? 0.5 : 0.3125, 1, 2));
    mesh::LayeredSolid fin;
    fin.kind = mesh::LayeredSolid::Kind::prism;
    fin.axis = 1;
    fin.from = 0;
    fin.to = 2 * u;
    for (const auto& [z, x] : std::vector<std::pair<double, double>>{{0.3125, 0.3125}, {0.3125, 0.6875}, {0.8125, 0.5625}, {0.8125, 0.4375}}) {
        fin.polygon.push_back({z * u, x * u, 0.0});
    }
    fin.region = 1;
    g.solids.push_back(fin);
    g.patches = {{"body", {0, 0, 0}, {1 * u, 2 * u, 0}}, {"gate", {0, 0, 1 * u}, {1 * u, 2 * u, 1 * u}}};
    const auto c = mesh::layered_partition3d(g);
    REQUIRE(c.has_value());
    mesh::MeshOptions3D o;
    o.max_size = 0.15 * u;
    o.interface_resolution = u / 64;
    auto m = mesh::generate_mesh(*c, o);
    INFO((m.has_value() ? std::string() : m.error().message));
    REQUIRE(m.has_value());
    return std::move(*m);
}

// As compare(), on the dyadic FinFET: a point x of the reference is k x on `a`.
Differences compare_scaled(const Solved& a, double k, const Solved& ref, int count) {
    const double u = std::ldexp(1.0, -14);
    std::mt19937 rng(64);
    std::uniform_real_distribution<double> U(0.0, 1.0);
    Differences d;
    for (int i = 0; i < count; ++i) {
        // Half the points in the fin's box, half anywhere.
        const mesh::Point x = i % 2 == 0 ? mesh::Point{(0.3125 + 0.375 * U(rng)) * u, 2 * U(rng) * u, (0.3125 + 0.5 * U(rng)) * u}
                                         : mesh::Point{U(rng) * u, 2 * U(rng) * u, U(rng) * u};
        const Hit ha = locate(a.mesh.simplices, {k * x[0], k * x[1], k * x[2]}), hr = locate(ref.mesh.simplices, x);
        const double pa = at(ha, a.psi), pr = at(hr, ref.psi);
        d.psi = std::max(d.psi, std::abs(pa - pr) / (std::abs(pr) + 1e-3));
        if (std::abs(pa - pr) > d.psi_abs) d.worst_at = {x[0] / u * um, x[1] / u * um, x[2] / u * um};
        d.psi_abs = std::max(d.psi_abs, std::abs(pa - pr));
        d.psi_rms += (pa - pr) * (pa - pr) / count;
        d.psi_range = std::max(d.psi_range, std::abs(pr));
        d.worst_min_weight = std::min({d.worst_min_weight, *std::ranges::min_element(ha.w), *std::ranges::min_element(hr.w)});
        if (all_silicon(ha, a.mesh) && all_silicon(hr, ref.mesh)) {
            ++d.density_points;
            d.n = std::max(d.n, std::abs(at(ha, a.n) - at(hr, ref.n)) / std::abs(at(hr, ref.n)));
            d.p = std::max(d.p, std::abs(at(ha, a.p) - at(hr, ref.p)) / std::abs(at(hr, ref.p)));
        }
    }
    d.psi_rms = std::sqrt(d.psi_rms);
    return d;
}

}  // namespace

TEST_CASE("interface pieces accuracy: the folded FinFET against the same FinFET cut exactly coplanar (Unit 64 IC3, recorded)",
          "[.interface_pieces_accuracy][solve][!shouldfail]") {
    const double k = 1.0 - 1e-9;
    const Solved exact = solve_device(dyadic_finfet(1.0, true));
    const Solved bent = solve_device(dyadic_finfet(k, true));
    // The floor: the uncrossed FinFET (no fold at either k) under the same scaling.
    const Solved plain = solve_device(dyadic_finfet(1.0, false));
    const Solved plain_k = solve_device(dyadic_finfet(k, false));
    const Differences d = compare_scaled(bent, k, exact, 200);
    WARN(std::format("IC3 fold: nodes exact {}, folded {}; uncrossed {}, scaled {}; psi up to {:.3e} V (coordinates in units of 0.61 um)", exact.mesh.mesh.node_count(),
                     bent.mesh.mesh.node_count(), plain.mesh.mesh.node_count(), plain_k.mesh.mesh.node_count(), d.psi_range));
    WARN(line("folded vs exact", d));
    WARN(line("uncrossed scaled vs uncrossed (the floor)", compare_scaled(plain_k, k, plain, 200)));
    CHECK(d.psi <= 1e-6);
    CHECK(d.n <= 1e-6);
    CHECK(d.p <= 1e-6);
}
