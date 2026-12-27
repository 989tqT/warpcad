#include "core/project/project_validator.hpp"

#include "core/math/mat3.hpp"
#include "core/math/quat.hpp"
#include "physics/mass_properties/mass_properties.hpp"

#include <fstream>
#include <set>

namespace warpcad::project {
namespace {

namespace fs = std::filesystem;
using validation::JsonValue;

bool has_non_empty_string(const JsonValue& obj, std::string_view key, std::string* out = nullptr) {
    const JsonValue* v = obj.find(key);
    if (!v || !v->is_string() || v->as_string().empty()) {
        return false;
    }
    if (out) {
        *out = v->as_string();
    }
    return true;
}

bool read_vec3(const JsonValue& val, math::Vec3& out) {
    if (!val.is_array() || val.as_array().size() != 3) {
        return false;
    }
    const auto& a = val.as_array();
    if (!a[0].is_number() || !a[1].is_number() || !a[2].is_number()) {
        return false;
    }
    out = {a[0].as_number(), a[1].as_number(), a[2].as_number()};
    return out.is_finite();
}

bool read_quat_wxyz(const JsonValue& val, math::Quat& out) {
    if (!val.is_array() || val.as_array().size() != 4) {
        return false;
    }
    const auto& a = val.as_array();
    if (!a[0].is_number() || !a[1].is_number() || !a[2].is_number() || !a[3].is_number()) {
        return false;
    }
    out = {a[0].as_number(), a[1].as_number(), a[2].as_number(), a[3].as_number()};
    return out.is_finite();
}

bool read_mat3(const JsonValue& val, math::Mat3& out) {
    if (!val.is_array() || val.as_array().size() != 3) {
        return false;
    }
    for (std::size_t r = 0; r < 3; ++r) {
        const auto& row = val.as_array()[r];
        if (!row.is_array() || row.as_array().size() != 3) {
            return false;
        }
        for (std::size_t c = 0; c < 3; ++c) {
            if (!row.as_array()[c].is_number()) {
                return false;
            }
            out(r, c) = row.as_array()[c].as_number();
        }
    }
    return out.is_finite();
}

bool is_allowed_category(std::string_view cat) {
    return cat == "structure" || cat == "propulsion" || cat == "power" ||
           cat == "navigation" || cat == "thermal" || cat == "payload";
}

bool is_path_within(const fs::path& root_canon, const fs::path& target_canon) {
    auto r = root_canon.begin();
    auto t = target_canon.begin();
    for (; r != root_canon.end(); ++r, ++t) {
        if (t == target_canon.end() || *r != *t) {
            return false;
        }
    }
    return true;
}

} // namespace

bool validate_asset_path(const fs::path& project_root,
                         std::string_view asset_path,
                         std::size_t max_asset_bytes,
                         std::string& error_out) {
    if (asset_path.empty()) {
        error_out = "asset_path cannot be empty";
        return false;
    }
    // reject null byte and windows drive/unc prefixes
    if (asset_path.find('\0') != std::string_view::npos) {
        error_out = "asset_path contains null byte";
        return false;
    }
    if (asset_path.size() >= 2 && asset_path[1] == ':') {
        error_out = "asset_path must not contain drive letter";
        return false;
    }
    if (asset_path.front() == '/' || asset_path.front() == '\\') {
        error_out = "asset_path must be relative";
        return false;
    }

    const fs::path rel(asset_path);
    if (rel.is_absolute() || rel.has_root_name() || rel.has_root_directory()) {
        error_out = "asset_path must be relative";
        return false;
    }
    for (const auto& part : rel) {
        if (part == "..") {
            error_out = "asset_path must not traverse parent directories";
            return false;
        }
    }

    if (project_root.empty()) {
        return true;
    }

    std::error_code ec;
    const fs::path root_canon = fs::weakly_canonical(project_root, ec);
    if (ec) {
        error_out = "cannot canonicalize project root";
        return false;
    }

    // inspect each path component on disk to reject symlink/reparse points
    fs::path cur = root_canon;
    for (const auto& part : rel) {
        if (part == "." || part.empty()) {
            continue;
        }
        cur /= part;
        const fs::file_status st = fs::symlink_status(cur, ec);
        if (ec) {
            // missing file allowed only if lexical checks passed
            return true;
        }
        if (fs::is_symlink(st)) {
            error_out = "asset_path must not traverse symlinks";
            return false;
        }
    }

    const fs::path target_canon = fs::weakly_canonical(project_root / rel, ec);
    if (ec || !is_path_within(root_canon, target_canon)) {
        error_out = "asset_path escapes project root";
        return false;
    }

    if (fs::is_regular_file(target_canon, ec) && !ec) {
        const auto sz = fs::file_size(target_canon, ec);
        if (ec || sz > max_asset_bytes) {
            error_out = "asset file exceeds size limit";
            return false;
        }
    }
    return true;
}

ValidationReport validate_project_json(std::string_view json_text,
                                       const fs::path& project_root,
                                       const ProjectLimits& limits) {
    ValidationReport report;
    const auto parsed = validation::parse_json(json_text, limits.json);
    if (!parsed.ok) {
        report.errors.push_back("json parse error: " + parsed.error);
        return report;
    }

    const JsonValue& root = parsed.value;
    if (!root.is_object()) {
        report.errors.push_back("project root must be a json object");
        return report;
    }

    if (!has_non_empty_string(root, "schema_version", &report.schema_version)) {
        report.errors.push_back("missing or invalid schema_version");
        return report;
    }
    if (report.schema_version != "0.1.0") {
        report.errors.push_back("unsupported schema_version: " + report.schema_version);
        return report;
    }

    const JsonValue* proj = root.find("project");
    if (!proj || !proj->is_object()) {
        report.errors.push_back("missing project metadata object");
    } else {
        if (!has_non_empty_string(*proj, "id")) {
            report.errors.push_back("missing project.id");
        }
        if (!has_non_empty_string(*proj, "name")) {
            report.errors.push_back("missing project.name");
        }
        if (!has_non_empty_string(*proj, "reference_frame")) {
            report.errors.push_back("missing project.reference_frame");
        }
    }

    const JsonValue* comps = root.find("components");
    if (!comps || !comps->is_array()) {
        report.errors.push_back("missing components array");
        return report;
    }
    if (comps->as_array().size() > limits.max_components) {
        report.errors.push_back("components array exceeds max_components limit");
        return report;
    }
    if (comps->as_array().empty()) {
        report.errors.push_back("project must contain at least one component");
        return report;
    }

    std::set<std::string> ids;
    std::vector<std::string> parent_refs;
    double total_dry_mass = 0.0;

    for (std::size_t i = 0; i < comps->as_array().size(); ++i) {
        const std::string prefix = "components[" + std::to_string(i) + "]: ";
        const JsonValue& c = comps->as_array()[i];
        if (!c.is_object()) {
            report.errors.push_back(prefix + "must be an object");
            continue;
        }

        std::string id;
        if (!has_non_empty_string(c, "id", &id)) {
            report.errors.push_back(prefix + "missing id");
        } else if (!ids.insert(id).second) {
            report.errors.push_back(prefix + "duplicate component id: " + id);
        }

        const JsonValue* parent = c.find("parent_id");
        if (parent && !parent->is_null()) {
            if (!parent->is_string() || parent->as_string().empty()) {
                report.errors.push_back(prefix + "invalid parent_id");
            } else {
                parent_refs.push_back(parent->as_string());
            }
        }

        std::string cat;
        if (!has_non_empty_string(c, "category", &cat) || !is_allowed_category(cat)) {
            report.errors.push_back(prefix + "invalid category");
        }

        const JsonValue* geom = c.find("geometry");
        if (geom && geom->is_object()) {
            const JsonValue* ap = geom->find("asset_path");
            if (ap && !ap->is_null()) {
                if (!ap->is_string()) {
                    report.errors.push_back(prefix + "geometry.asset_path must be string or null");
                } else {
                    std::string path_err;
                    if (!validate_asset_path(project_root, ap->as_string(),
                                             limits.max_asset_bytes, path_err)) {
                        report.errors.push_back(prefix + path_err);
                    }
                }
            }
        }

        const JsonValue* xf = c.find("transform");
        if (!xf || !xf->is_object()) {
            report.errors.push_back(prefix + "missing transform object");
        } else {
            math::Vec3 pos;
            const JsonValue* pval = xf->find("position_m");
            if (!pval || !read_vec3(*pval, pos)) {
                report.errors.push_back(prefix + "invalid transform.position_m");
            }
            math::Quat q;
            const JsonValue* qval = xf->find("orientation_quat_wxyz");
            if (!qval || !read_quat_wxyz(*qval, q) || !q.is_unit(limits.quat_tolerance)) {
                report.errors.push_back(prefix + "invalid or non-unit orientation_quat_wxyz");
            }
        }

        const JsonValue* mp = c.find("mass_properties");
        if (!mp || !mp->is_object()) {
            report.errors.push_back(prefix + "missing mass_properties object");
        } else {
            const JsonValue* dm = mp->find("dry_mass_kg");
            const JsonValue* pm = mp->find("propellant_mass_kg");
            if (!dm || !dm->is_number() || dm->as_number() < 0.0) {
                report.errors.push_back(prefix + "invalid dry_mass_kg");
            } else {
                total_dry_mass += dm->as_number();
            }
            if (pm && (!pm->is_number() || pm->as_number() < 0.0)) {
                report.errors.push_back(prefix + "invalid propellant_mass_kg");
            }

            math::Mat3 inertia;
            const JsonValue* iv = mp->find("inertia_tensor_kg_m2");
            if (!iv || !read_mat3(*iv, inertia)) {
                report.errors.push_back(prefix + "invalid inertia_tensor_kg_m2");
            } else {
                const physics::MassProperties check{
                    (dm && dm->is_number()) ? dm->as_number() : 0.0,
                    {},
                    inertia,
                };
                if (!check.is_valid_inertia()) {
                    report.errors.push_back(prefix + "inertia tensor violates symmetry or triangle inequality");
                }
            }
        }
    }

    for (const auto& pid : parent_refs) {
        if (ids.find(pid) == ids.end()) {
            report.errors.push_back("unresolved parent_id reference: " + pid);
        }
    }

    if (total_dry_mass <= 0.0) {
        report.errors.push_back("total spacecraft dry mass must be greater than zero");
    }

    report.component_count = comps->as_array().size();
    report.total_dry_mass_kg = total_dry_mass;
    report.ok = report.errors.empty();
    return report;
}

ValidationReport validate_project_file(const fs::path& file_path, const ProjectLimits& limits) {
    ValidationReport report;
    std::error_code ec;
    const fs::file_status st = fs::symlink_status(file_path, ec);
    if (ec || !fs::exists(st)) {
        report.errors.push_back("project file does not exist");
        return report;
    }
    if (fs::is_symlink(st)) {
        report.errors.push_back("project file must not be a symlink");
        return report;
    }
    if (!fs::is_regular_file(st)) {
        report.errors.push_back("project path must be a regular file");
        return report;
    }
    const auto sz = fs::file_size(file_path, ec);
    if (ec || sz > limits.json.max_bytes) {
        report.errors.push_back("project file exceeds max_bytes limit");
        return report;
    }

    std::ifstream in(file_path, std::ios::binary);
    if (!in) {
        report.errors.push_back("cannot open project file");
        return report;
    }
    std::string content(static_cast<std::size_t>(sz), '\0');
    if (sz > 0 && !in.read(content.data(), static_cast<std::streamsize>(sz))) {
        report.errors.push_back("failed reading project file");
        return report;
    }

    const fs::path root = file_path.parent_path().empty() ? fs::path(".") : file_path.parent_path();
    return validate_project_json(content, root, limits);
}

} // namespace warpcad::project
