//  SPDX-License-Identifier: BSD-3-Clause
//
// SUPdemoCli.hpp — command-line overrides and run_meta.json for the SUP demos (2026-12-09).
//
// Every option is optional; without arguments a demo runs with its built-in values, so the default behaviour is
// unchanged. Accepted forms: "--key value" and "--key=value"; "--help" lists the keys a demo accepts. Unknown keys and
// malformed numbers stop the program with exit code 2, so a typo cannot silently fall back to a default.
//
// Force model (shared by all demos that use load_sup_model):
//   --model <file>   model file; absolute, relative to the working directory, or a name in kernel/DEMUserScripts
//   --roll <0|1|2>   rewrite "constexpr int SUP_ROLL_MODE = N;" before JIT (A/B/C, see ForceModelSUP.cu)
//   --lpair <0..5>   rewrite "constexpr int SUP_LPAIR_MODE = N;" (0 = 261207 A-side l, 2 = default harmonic l_p)
// Without any of the three, the demo calls ReadContactForceModel("ForceModelSUP.cu") exactly as before. With a
// rewrite, the literal must occur exactly once (same guard as SUPtest_SingleContact). run_meta.json records the
// SHA-256 of the model text that was actually compiled; with --model/--roll/--lpair that text is also saved as
// model_used.cu in the output directory.

#pragma once

#include <DEM/API.h>

#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <ctime>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <memory>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

namespace supcli {

// ---------------------------------------------------------------- SHA-256 (FIPS 180-4), hex digest
inline std::string sha256_hex(const std::string& data) {
    static const uint32_t K[64] = {
        0x428a2f98, 0x71374491, 0xb5c0fbcf, 0xe9b5dba5, 0x3956c25b, 0x59f111f1, 0x923f82a4, 0xab1c5ed5,
        0xd807aa98, 0x12835b01, 0x243185be, 0x550c7dc3, 0x72be5d74, 0x80deb1fe, 0x9bdc06a7, 0xc19bf174,
        0xe49b69c1, 0xefbe4786, 0x0fc19dc6, 0x240ca1cc, 0x2de92c6f, 0x4a7484aa, 0x5cb0a9dc, 0x76f988da,
        0x983e5152, 0xa831c66d, 0xb00327c8, 0xbf597fc7, 0xc6e00bf3, 0xd5a79147, 0x06ca6351, 0x14292967,
        0x27b70a85, 0x2e1b2138, 0x4d2c6dfc, 0x53380d13, 0x650a7354, 0x766a0abb, 0x81c2c92e, 0x92722c85,
        0xa2bfe8a1, 0xa81a664b, 0xc24b8b70, 0xc76c51a3, 0xd192e819, 0xd6990624, 0xf40e3585, 0x106aa070,
        0x19a4c116, 0x1e376c08, 0x2748774c, 0x34b0bcb5, 0x391c0cb3, 0x4ed8aa4a, 0x5b9cca4f, 0x682e6ff3,
        0x748f82ee, 0x78a5636f, 0x84c87814, 0x8cc70208, 0x90befffa, 0xa4506ceb, 0xbef9a3f7, 0xc67178f2};
    uint32_t h[8] = {0x6a09e667, 0xbb67ae85, 0x3c6ef372, 0xa54ff53a, 0x510e527f, 0x9b05688c, 0x1f83d9ab, 0x5be0cd19};
    std::string msg = data;
    const uint64_t bitlen = (uint64_t)data.size() * 8u;
    msg.push_back((char)0x80);
    while (msg.size() % 64 != 56)
        msg.push_back((char)0);
    for (int i = 7; i >= 0; --i)
        msg.push_back((char)((bitlen >> (i * 8)) & 0xffu));
    auto rotr = [](uint32_t x, int n) { return (x >> n) | (x << (32 - n)); };
    for (size_t off = 0; off < msg.size(); off += 64) {
        uint32_t w[64];
        for (int i = 0; i < 16; i++) {
            const unsigned char* p = reinterpret_cast<const unsigned char*>(msg.data() + off + 4 * i);
            w[i] = ((uint32_t)p[0] << 24) | ((uint32_t)p[1] << 16) | ((uint32_t)p[2] << 8) | (uint32_t)p[3];
        }
        for (int i = 16; i < 64; i++) {
            const uint32_t s0 = rotr(w[i - 15], 7) ^ rotr(w[i - 15], 18) ^ (w[i - 15] >> 3);
            const uint32_t s1 = rotr(w[i - 2], 17) ^ rotr(w[i - 2], 19) ^ (w[i - 2] >> 10);
            w[i] = w[i - 16] + s0 + w[i - 7] + s1;
        }
        uint32_t a = h[0], b = h[1], c = h[2], d = h[3], e = h[4], f = h[5], g = h[6], hh = h[7];
        for (int i = 0; i < 64; i++) {
            const uint32_t S1 = rotr(e, 6) ^ rotr(e, 11) ^ rotr(e, 25);
            const uint32_t ch = (e & f) ^ (~e & g);
            const uint32_t t1 = hh + S1 + ch + K[i] + w[i];
            const uint32_t S0 = rotr(a, 2) ^ rotr(a, 13) ^ rotr(a, 22);
            const uint32_t maj = (a & b) ^ (a & c) ^ (b & c);
            const uint32_t t2 = S0 + maj;
            hh = g;
            g = f;
            f = e;
            e = d + t1;
            d = c;
            c = b;
            b = a;
            a = t1 + t2;
        }
        h[0] += a;
        h[1] += b;
        h[2] += c;
        h[3] += d;
        h[4] += e;
        h[5] += f;
        h[6] += g;
        h[7] += hh;
    }
    std::ostringstream os;
    for (int i = 0; i < 8; i++)
        os << std::hex << std::setw(8) << std::setfill('0') << h[i];
    return os.str();
}

inline std::string read_text(const std::filesystem::path& p) {
    std::ifstream f(p, std::ios::binary);
    std::stringstream ss;
    ss << f.rdbuf();
    return ss.str();
}

inline std::string json_escape(const std::string& s) {
    std::ostringstream os;
    for (unsigned char c : s) {
        switch (c) {
            case '"':
                os << "\\\"";
                break;
            case '\\':
                os << "\\\\";
                break;
            case '\n':
                os << "\\n";
                break;
            case '\r':
                os << "\\r";
                break;
            case '\t':
                os << "\\t";
                break;
            default:
                if (c < 0x20)
                    os << "\\u" << std::hex << std::setw(4) << std::setfill('0') << (int)c << std::dec;
                else
                    os << c;
        }
    }
    return os.str();
}

inline std::string jstr(const std::string& s) {
    return "\"" + json_escape(s) + "\"";
}

inline std::string fmt_num(double v) {
    if (!std::isfinite(v))
        return "null";  // keep run_meta.json valid JSON
    std::ostringstream os;
    os << std::setprecision(10) << v;
    return os.str();
}

inline std::string iso_now() {
    const std::time_t t = std::time(nullptr);
    char buf[64];
    std::strftime(buf, sizeof(buf), "%Y-%m-%dT%H:%M:%S%z", std::localtime(&t));
    return buf;
}

[[noreturn]] inline void die(const std::string& msg) {
    std::cerr << "[SUPdemoCli] " << msg << std::endl;
    std::exit(2);
}

// ---------------------------------------------------------------- argument parser
class Cli {
  public:
    Cli(int argc, char** argv, std::string program, std::vector<std::string> allowed)
        : program_(std::move(program)), allowed_(std::move(allowed)) {
        for (int i = 0; i < argc; i++)
            argv_.emplace_back(argv[i]);
        for (int i = 1; i < argc; i++) {
            std::string a = argv[i];
            if (a == "--help" || a == "-h") {
                std::cout << program_ << " options (all optional; defaults reproduce the built-in run):\n";
                for (const auto& k : allowed_)
                    std::cout << "  --" << k << " <value>\n";
                std::exit(0);
            }
            if (a.rfind("--", 0) != 0)
                die("unexpected argument '" + a + "' (use --key value)");
            std::string key = a.substr(2), val;
            const size_t eq = key.find('=');
            if (eq != std::string::npos) {
                val = key.substr(eq + 1);
                key = key.substr(0, eq);
            } else {
                if (i + 1 >= argc)
                    die("missing value for --" + key);
                val = argv[++i];
            }
            bool ok = false;
            for (const auto& k : allowed_)
                ok = ok || (k == key);
            if (!ok) {
                std::string list;
                for (const auto& k : allowed_)
                    list += " --" + k;
                die("unknown option --" + key + " for " + program_ + "; accepted:" + list);
            }
            if (given_.count(key))
                die("option --" + key + " given twice");
            given_[key] = val;
        }
    }

    bool has(const std::string& k) const { return given_.count(k) > 0; }

    std::string s(const std::string& k, const std::string& def) {
        const std::string v = has(k) ? given_.at(k) : def;
        eff_[k] = jstr(v);
        return v;
    }
    double d(const std::string& k, double def) {
        const double v = has(k) ? to_double(k, given_.at(k)) : def;
        eff_[k] = fmt_num(v);
        return v;
    }
    float f(const std::string& k, float def) {
        const float v = has(k) ? (float)to_double(k, given_.at(k)) : def;
        eff_[k] = fmt_num(v);
        return v;
    }
    int i(const std::string& k, int def) {
        int v = def;
        if (has(k)) {
            const std::string& t = given_.at(k);
            size_t pos = 0;
            long long x = 0;
            try {
                x = std::stoll(t, &pos);
            } catch (...) {
                pos = std::string::npos;
            }
            if (pos != t.size())
                die("--" + k + " expects an integer, got '" + t + "'");
            v = (int)x;
        }
        eff_[k] = std::to_string(v);
        return v;
    }
    // Comma-separated list of numbers, e.g. --levels 1,2
    std::vector<float> fv(const std::string& k, const std::vector<float>& def) {
        std::vector<float> v = def;
        if (has(k)) {
            v.clear();
            std::stringstream ss(given_.at(k));
            std::string item;
            while (std::getline(ss, item, ','))
                v.push_back((float)to_double(k, item));
        }
        std::string js = "[";
        for (size_t j = 0; j < v.size(); j++)
            js += (j ? "," : "") + fmt_num(v[j]);
        eff_[k] = js + "]";
        return v;
    }

    const std::string& program() const { return program_; }
    const std::vector<std::string>& argv() const { return argv_; }
    const std::map<std::string, std::string>& effective() const { return eff_; }
    const std::map<std::string, std::string>& given() const { return given_; }

  private:
    static double to_double(const std::string& k, const std::string& t) {
        size_t pos = 0;
        double x = 0;
        try {
            x = std::stod(t, &pos);
        } catch (...) {
            pos = std::string::npos;
        }
        if (pos != t.size())
            die("--" + k + " expects a number, got '" + t + "'");
        return x;
    }

    std::string program_;
    std::vector<std::string> allowed_;
    std::vector<std::string> argv_;
    std::map<std::string, std::string> given_;
    std::map<std::string, std::string> eff_;  // key -> JSON value actually used
};

// ---------------------------------------------------------------- force model
struct ModelInfo {
    std::string source = "default";  // "default" = ReadContactForceModel(name) unchanged; "custom" = rewritten text
    std::string path;                // resolved file the text came from
    std::string sha256;              // of the text handed to the JIT
    int roll = -1;                   // -1 = as in file
    int lpair = -1;
    std::string text;
};

inline void rewrite_constexpr(std::string& text, const std::string& key, int value, int lo, int hi) {
    if (value < lo || value > hi)
        die(key + " value " + std::to_string(value) + " out of range [" + std::to_string(lo) + "," +
            std::to_string(hi) + "]");
    const size_t p = text.find(key);
    if (p == std::string::npos || text.find(key, p + 1) != std::string::npos)
        die("model text must contain '" + key + "' exactly once");
    const size_t q = p + key.size();
    if (q >= text.size() || text[q] < '0' || text[q] > '9' || (q + 1 < text.size() && text[q + 1] != ';'))
        die("'" + key + "' is not followed by a single digit and ';'");
    text[q] = (char)('0' + value);
}

// Loads the SUP model. Without --model/--roll/--lpair this is exactly ReadContactForceModel(default_name).
inline std::shared_ptr<deme::DEMForceModel> load_sup_model(deme::DEMSolver& sim,
                                                           Cli& cli,
                                                           ModelInfo& mi,
                                                           const std::string& default_name = "ForceModelSUP.cu") {
    const bool custom = cli.has("model") || cli.has("roll") || cli.has("lpair");
    const std::string name = cli.s("model", default_name);
    std::filesystem::path p(name);
    if (!std::filesystem::exists(p))
        p = deme::USER_SCRIPT_PATH / name;
    if (!std::filesystem::exists(p))
        die("force model file not found: " + name);
    mi.path = std::filesystem::absolute(p).string();
    mi.text = read_text(p);
    if (!custom) {
        mi.source = "default";
        mi.sha256 = sha256_hex(mi.text);
        return sim.ReadContactForceModel(default_name);
    }
    mi.source = "custom";
    if (cli.has("roll")) {
        mi.roll = cli.i("roll", -1);
        rewrite_constexpr(mi.text, "constexpr int SUP_ROLL_MODE = ", mi.roll, 0, 2);
    }
    if (cli.has("lpair")) {
        mi.lpair = cli.i("lpair", -1);
        rewrite_constexpr(mi.text, "constexpr int SUP_LPAIR_MODE = ", mi.lpair, 0, 5);
    }
    mi.sha256 = sha256_hex(mi.text);
    return sim.DefineContactForceModel(mi.text);
}

// ---------------------------------------------------------------- run_meta.json
class RunMeta {
  public:
    explicit RunMeta(const Cli& cli) : cli_(cli), started_(iso_now()), t0_(std::chrono::steady_clock::now()) {}

    void set_out_dir(const std::filesystem::path& d) { out_dir_ = d; }
    void set_model(const ModelInfo& mi) {
        model_ = mi;
        has_model_ = true;
    }
    // Extra fields; value must already be valid JSON (use jstr / fmt_num).
    void put(const std::string& key, const std::string& json_value) {
        for (auto& kv : extra_)
            if (kv.first == key) {
                kv.second = json_value;
                return;
            }
        extra_.emplace_back(key, json_value);
    }
    void put_num(const std::string& key, double v) { put(key, fmt_num(v)); }
    void put_str(const std::string& key, const std::string& v) { put(key, jstr(v)); }

    void write(const std::string& status) const {
        if (out_dir_.empty())
            return;
        if (has_model_ && model_.source == "custom" && !model_written_) {
            std::ofstream f(out_dir_ / "model_used.cu", std::ios::binary);
            f << model_.text;
            model_written_ = true;
        }
        const double wall =
            std::chrono::duration<double>(std::chrono::steady_clock::now() - t0_).count();
        std::ostringstream o;
        o << "{\n";
        o << "  \"schema\": \"sup_run_meta/1\",\n";
        o << "  \"program\": " << jstr(cli_.program()) << ",\n";
        o << "  \"status\": " << jstr(status) << ",\n";
        o << "  \"argv\": [";
        for (size_t j = 0; j < cli_.argv().size(); j++)
            o << (j ? ", " : "") << jstr(cli_.argv()[j]);
        o << "],\n";
        o << "  \"cwd\": " << jstr(std::filesystem::current_path().string()) << ",\n";
        o << "  \"out_dir\": " << jstr(std::filesystem::absolute(out_dir_).string()) << ",\n";
        o << "  \"started\": " << jstr(started_) << ",\n";
        o << "  \"updated\": " << jstr(iso_now()) << ",\n";
        o << "  \"wall_s\": " << fmt_num(wall) << ",\n";
        o << "  \"params\": {";
        bool first = true;
        for (const auto& kv : cli_.effective()) {
            o << (first ? "\n" : ",\n") << "    " << jstr(kv.first) << ": " << kv.second;
            first = false;
        }
        o << (first ? "},\n" : "\n  },\n");
        if (has_model_) {
            o << "  \"model\": {\"source\": " << jstr(model_.source) << ", \"path\": " << jstr(model_.path)
              << ", \"sha256\": " << jstr(model_.sha256) << ", \"sha12\": " << jstr(model_.sha256.substr(0, 12))
              << ", \"roll\": " << model_.roll << ", \"lpair\": " << model_.lpair << "},\n";
        }
        o << "  \"extra\": {";
        first = true;
        for (const auto& kv : extra_) {
            o << (first ? "\n" : ",\n") << "    " << jstr(kv.first) << ": " << kv.second;
            first = false;
        }
        o << (first ? "}\n" : "\n  }\n");
        o << "}\n";
        const auto tmp = out_dir_ / "run_meta.json.tmp";
        {
            std::ofstream f(tmp, std::ios::binary);
            f << o.str();
        }
        std::error_code ec;
        std::filesystem::rename(tmp, out_dir_ / "run_meta.json", ec);
    }

  private:
    const Cli& cli_;
    std::string started_;
    std::chrono::steady_clock::time_point t0_;
    std::filesystem::path out_dir_;
    ModelInfo model_;
    bool has_model_ = false;
    mutable bool model_written_ = false;
    std::vector<std::pair<std::string, std::string>> extra_;
};

// ---------------------------------------------------------------- output directory
// Legacy (no --out): keep the demo's own behaviour (clear_legacy = clear contents of an existing directory).
// With --out: create it (with parents); an existing non-empty directory is cleared only if it holds a run_meta.json
// from an earlier run, otherwise the program stops, so a mistyped path cannot wipe unrelated files.
inline void prepare_out_dir(const std::filesystem::path& d, bool user_given, bool clear_legacy) {
    namespace fs = std::filesystem;
    if (!fs::exists(d)) {
        fs::create_directories(d);
        return;
    }
    if (!fs::is_directory(d))
        die("output path exists and is not a directory: " + d.string());
    bool clear = false;
    if (!user_given) {
        clear = clear_legacy;
    } else if (!fs::is_empty(d)) {
        if (!fs::exists(d / "run_meta.json"))
            die("refusing to reuse non-empty directory without run_meta.json: " + d.string());
        clear = true;
    }
    if (clear)
        for (const auto& e : fs::directory_iterator(d))
            fs::remove_all(e.path());
}

}  // namespace supcli
