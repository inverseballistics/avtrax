#include <fstream>
#include <sstream>
#include <vector>
#include <string>
#include <iostream>
#include <limits>
#include <algorithm>
#include <cctype>
#ifndef _USE_MATH_DEFINES
#define _USE_MATH_DEFINES
#endif
#include <cmath>

namespace avtrax {

    // trim helpers
    inline std::string trim(const std::string& s) {
        auto a = s.begin(), b = s.end();
        while (a != b && std::isspace((unsigned char)*a)) ++a;
        while (b != a && std::isspace((unsigned char)*(b - 1))) --b;
        return std::string(a, b);
    }
    inline std::string tolower_copy(std::string s) {
        std::transform(s.begin(), s.end(), s.begin(),
            [](unsigned char c) { return std::tolower(c); });
        return s;
    }
    inline double deg2rad(double d) { return d * M_PI / 180.0; }

    // Map an identifier (header token) to a canonical field tag we handle.
    inline std::string canonical_tag(std::string ident) {
        ident = trim(ident);
        ident = tolower_copy(ident);
        // strip punctuation like trailing commas
        if (!ident.empty() && (ident.back() == ',')) ident.pop_back();

        if (ident == "altitude_at_apogee" || ident == "apogee" || ident == "apogee_altitude")
            return "altitude_at_apogee";
        if (ident == "elevation" || ident == "theta" || ident == "discharge_angle" || ident == "launch_angle")
            return "elevation";
        if (ident == "initial_velocity" || ident == "velocity" || ident == "discharge_velocity" || ident == "v0")
            return "initial_velocity";
        if (ident == "mass") return "mass";

        // wind components (optional future expansion)
        if (ident == "wind_u" || ident == "wind_x") return "wind_x";
        if (ident == "wind_v" || ident == "wind_y") return "wind_y";
        if (ident == "wind_w" || ident == "wind_z") return "wind_z";

        // pass-through unknown (caller can ignore)
        return ident;
    }

    /**
     * Load flight reports from a file with a header line of variable identifiers:
     * Example:
     *   altitude_at_apogee, elevation, initial_velocity
     *   450, 9, 199
     *   445, 13, 200.5
     *
     * - elevation is assumed DEGREES in the file and converted to radians.
     * - optional clamping of elevation to [clamp_min_deg, clamp_max_deg] before conversion.
     * - returns vector<flight_report>.
     * - if out_header is non-null, it is filled with the canonical identifiers in file order.
     */
    std::vector<avtrax::flight_report>
        load_flight_reports_with_header(const std::string& path,
            std::vector<std::string>* out_header = nullptr,
            bool clamp_elevation_deg = true,
            double clamp_min_deg = 0.0,
            double clamp_max_deg = 15.0)
    {
        std::vector<avtrax::flight_report> reports;

        std::ifstream in(path);
        if (!in) {
            std::cerr << "[load_flight_reports_with_header] Could not open: " << path << "\n";
            return reports;
        }

        // --- read header line ---
        std::string header_line;
        if (!std::getline(in, header_line)) {
            std::cerr << "[load_flight_reports_with_header] Empty file: " << path << "\n";
            return reports;
        }
        // strip comments
        auto p = header_line.find('#');
        if (p != std::string::npos) header_line = header_line.substr(0, p);

        p = header_line.find("//");
        if (p != std::string::npos) header_line = header_line.substr(0, p);

        // replace commas/tabs with spaces and split
        for (char& c : header_line) if (c == ',' || c == '\t') c = ' ';
        std::istringstream hss(header_line);
        std::vector<std::string> raw_idents;
        for (std::string tok; hss >> tok; ) raw_idents.push_back(tok);

        if (raw_idents.empty()) {
            std::cerr << "[load_flight_reports_with_header] No identifiers found in header.\n";
            return reports;
        }

        std::vector<std::string> idents;
        idents.reserve(raw_idents.size());
        for (auto& s : raw_idents) idents.push_back(canonical_tag(s));
        if (out_header) *out_header = idents; // report canonicalized order

        // --- read data lines ---
        std::string line;
        std::size_t line_no = 1;

        while (std::getline(in, line)) {
            ++line_no;

            // strip comments
            auto p = line.find('#');
            if (p != std::string::npos) line = line.substr(0, p);

            p = line.find("//");
            if (p != std::string::npos) line = line.substr(0, p);

            // normalize delimiters
            for (char& c : line) if (c == ',' || c == '\t') c = ' ';
            line = trim(line);
            if (line.empty()) continue;

            // read exactly idents.size() doubles
            std::istringstream iss(line);
            std::vector<double> vals; vals.reserve(idents.size());
            for (std::size_t k = 0; k < idents.size(); ++k) {
                double v;
                if (!(iss >> v)) {
                    std::cerr << "[load_flight_reports_with_header] Parse error at line "
                        << line_no << " (expected " << idents.size()
                        << " values): \"" << line << "\"\n";
                    vals.clear();
                    break;
                }
                vals.push_back(v);
            }
            if (vals.size() != idents.size()) continue;

            // build a flight_report
            avtrax::flight_report fr;
            fr.variables_by_name.clear(); // ensure fresh

            // default: zero wind; elevation, v0 to be set if present
            for (std::size_t k = 0; k < idents.size(); ++k) {
                const std::string& tag = idents[k];
                const double v = vals[k];

                if (tag == "altitude_at_apogee") {
                    // store as y() so altitude_at_apogee() works
                    fr.position_at_apogee.y() = v;
                }
                else if (tag == "elevation") {
                    double angle_deg = v;
                    if (clamp_elevation_deg) {
                        if (angle_deg < clamp_min_deg) angle_deg = clamp_min_deg;
                        if (angle_deg > clamp_max_deg) angle_deg = clamp_max_deg;
                    }
                    fr.elevation = deg2rad(angle_deg); // radians
                }
                else if (tag == "initial_velocity") {
                    fr.initial_velocity = v;
                }
                else if (tag == "mass") {
                    fr.mass = v;
                }
                else if (tag == "wind_x") {
                    fr.wind_velocity.x() = v;
                }
                else if (tag == "wind_y") {
                    fr.wind_velocity.y() = v;
                }
                else if (tag == "wind_z") {
                    fr.wind_velocity.z() = v;
                }
                else {
                    // Unknown tag: silently ignore (or log once)
                    static bool warned = false;
                    if (!warned) {
                        std::cerr << "[load_flight_reports_with_header] Warning: unknown identifier '"
                            << tag << "' (line " << line_no << "). Field ignored.\n";
                        warned = true;
                    }
                }
            }

            // No need to pre-fill variables_by_name here; get_variable_by_name()
            // will populate pointers lazily and uses position_at_apogee.y()
            // for "altitude_at_apogee".

            reports.push_back(std::move(fr));
        }

        return reports;
    }

} // namespace avtrax