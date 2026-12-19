#pragma once
#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <stdexcept>
#include <string>
#include <vector>

#ifdef CRUCIBLE_HAS_ZLIB
#include <zlib.h>
#endif

// ==========================================================================
// PNG PLOT PRIMITIVES -- std-only canvas, rasteriser, colormaps, 5x7 font
// PNG uses zlib compression when available at build time, with a stored-block
// fallback so no compression runtime is mandatory.
// ==========================================================================

namespace png {

struct RGB {
    uint8_t r = 0, g = 0, b = 0;
};

inline RGB rgb(int r, int g, int b) {
    return RGB{static_cast<uint8_t>(std::clamp(r, 0, 255)),
               static_cast<uint8_t>(std::clamp(g, 0, 255)),
               static_cast<uint8_t>(std::clamp(b, 0, 255))};
}

inline RGB colormap(double t, int kind = 0) {
    t = std::clamp(t, 0.0, 1.0);
    static const double VIRIDIS[10][3] = {
        {0.267,0.005,0.329},{0.283,0.141,0.458},{0.254,0.265,0.530},{0.207,0.372,0.553},
        {0.164,0.471,0.558},{0.128,0.567,0.551},{0.135,0.659,0.518},{0.267,0.749,0.441},
        {0.478,0.821,0.318},{0.993,0.906,0.144}
    };
    static const double TURBO[10][3] = {
        {0.190,0.072,0.232},{0.276,0.365,0.890},{0.178,0.698,0.988},{0.102,0.938,0.725},
        {0.420,0.992,0.421},{0.780,0.914,0.227},{0.992,0.667,0.165},{0.968,0.365,0.094},
        {0.792,0.147,0.043},{0.479,0.016,0.011}
    };
    const auto& table = (kind == 1) ? VIRIDIS : TURBO;
    double x = t * 9.0;
    int i = std::min(8, static_cast<int>(x));
    double f = x - i;
    double r = table[i][0] * (1 - f) + table[i + 1][0] * f;
    double g = table[i][1] * (1 - f) + table[i + 1][1] * f;
    double b = table[i][2] * (1 - f) + table[i + 1][2] * f;
    return rgb(static_cast<int>(r * 255.0 + 0.5), static_cast<int>(g * 255.0 + 0.5),
               static_cast<int>(b * 255.0 + 0.5));
}

inline const uint8_t* glyph_rows(char c) {
    static const uint8_t SPACE[7] = {0,0,0,0,0,0,0};
    static const uint8_t A[7] = {0x0E,0x11,0x11,0x1F,0x11,0x11,0x11};
    static const uint8_t B[7] = {0x1E,0x11,0x11,0x1E,0x11,0x11,0x1E};
    static const uint8_t C[7] = {0x0E,0x11,0x10,0x10,0x10,0x11,0x0E};
    static const uint8_t D[7] = {0x1E,0x11,0x11,0x11,0x11,0x11,0x1E};
    static const uint8_t E[7] = {0x1F,0x10,0x10,0x1E,0x10,0x10,0x1F};
    static const uint8_t F[7] = {0x1F,0x10,0x10,0x1E,0x10,0x10,0x10};
    static const uint8_t G[7] = {0x0E,0x11,0x10,0x17,0x11,0x11,0x0E};
    static const uint8_t H[7] = {0x11,0x11,0x11,0x1F,0x11,0x11,0x11};
    static const uint8_t I[7] = {0x0E,0x04,0x04,0x04,0x04,0x04,0x0E};
    static const uint8_t J[7] = {0x07,0x02,0x02,0x02,0x02,0x12,0x0C};
    static const uint8_t K[7] = {0x11,0x12,0x14,0x18,0x14,0x12,0x11};
    static const uint8_t L[7] = {0x10,0x10,0x10,0x10,0x10,0x10,0x1F};
    static const uint8_t M[7] = {0x11,0x1B,0x15,0x15,0x11,0x11,0x11};
    static const uint8_t N[7] = {0x11,0x19,0x15,0x13,0x11,0x11,0x11};
    static const uint8_t O[7] = {0x0E,0x11,0x11,0x11,0x11,0x11,0x0E};
    static const uint8_t P[7] = {0x1E,0x11,0x11,0x1E,0x10,0x10,0x10};
    static const uint8_t Q[7] = {0x0E,0x11,0x11,0x11,0x15,0x12,0x0D};
    static const uint8_t R[7] = {0x1E,0x11,0x11,0x1E,0x14,0x12,0x11};
    static const uint8_t S[7] = {0x0F,0x10,0x10,0x0E,0x01,0x01,0x1E};
    static const uint8_t T[7] = {0x1F,0x04,0x04,0x04,0x04,0x04,0x04};
    static const uint8_t U[7] = {0x11,0x11,0x11,0x11,0x11,0x11,0x0E};
    static const uint8_t V[7] = {0x11,0x11,0x11,0x11,0x11,0x0A,0x04};
    static const uint8_t W[7] = {0x11,0x11,0x11,0x15,0x15,0x1B,0x11};
    static const uint8_t X[7] = {0x11,0x11,0x0A,0x04,0x0A,0x11,0x11};
    static const uint8_t Y[7] = {0x11,0x11,0x0A,0x04,0x04,0x04,0x04};
    static const uint8_t Z[7] = {0x1F,0x01,0x02,0x04,0x08,0x10,0x1F};
    static const uint8_t D0[7] = {0x0E,0x11,0x13,0x15,0x19,0x11,0x0E};
    static const uint8_t D1[7] = {0x04,0x0C,0x04,0x04,0x04,0x04,0x0E};
    static const uint8_t D2[7] = {0x0E,0x11,0x01,0x02,0x04,0x08,0x1F};
    static const uint8_t D3[7] = {0x1E,0x01,0x01,0x0E,0x01,0x01,0x1E};
    static const uint8_t D4[7] = {0x02,0x06,0x0A,0x12,0x1F,0x02,0x02};
    static const uint8_t D5[7] = {0x1F,0x10,0x1E,0x01,0x01,0x11,0x0E};
    static const uint8_t D6[7] = {0x06,0x08,0x10,0x1E,0x11,0x11,0x0E};
    static const uint8_t D7[7] = {0x1F,0x01,0x02,0x04,0x08,0x08,0x08};
    static const uint8_t D8[7] = {0x0E,0x11,0x11,0x0E,0x11,0x11,0x0E};
    static const uint8_t D9[7] = {0x0E,0x11,0x11,0x0F,0x01,0x02,0x0C};
    static const uint8_t DOT[7] = {0,0,0,0,0,0x0C,0x0C};
    static const uint8_t COMMA[7] = {0,0,0,0,0,0x0C,0x08};
    static const uint8_t COLON[7] = {0,0x0C,0x0C,0,0x0C,0x0C,0};
    static const uint8_t MINUS[7] = {0,0,0,0x0E,0,0,0};
    static const uint8_t PLUS[7] = {0,0x04,0x04,0x1F,0x04,0x04,0};
    static const uint8_t SLASH[7] = {0x01,0x02,0x02,0x04,0x08,0x08,0x10};
    static const uint8_t LP[7] = {0x02,0x04,0x08,0x08,0x08,0x04,0x02};
    static const uint8_t RP[7] = {0x08,0x04,0x02,0x02,0x02,0x04,0x08};
    static const uint8_t US[7] = {0,0,0,0,0,0,0x1F};
    static const uint8_t EQ[7] = {0,0,0x1F,0,0x1F,0,0};
    static const uint8_t LB[7] = {0x0E,0x08,0x08,0x08,0x08,0x08,0x0E};
    static const uint8_t RB[7] = {0x0E,0x02,0x02,0x02,0x02,0x02,0x0E};
    static const uint8_t BANG[7] = {0x04,0x04,0x04,0x04,0x04,0,0x04};
    static const uint8_t QM[7] = {0x0E,0x11,0x01,0x02,0x04,0,0x04};
    static const uint8_t PCT[7] = {0x19,0x19,0x02,0x04,0x08,0x13,0x13};
    static const uint8_t STAR[7] = {0,0x04,0x15,0x0E,0x15,0x04,0};
    static const uint8_t GT[7] = {0x10,0x08,0x04,0x02,0x04,0x08,0x10};
    static const uint8_t LT[7] = {0x02,0x04,0x08,0x10,0x08,0x04,0x02};
    static const uint8_t HASH[7] = {0x0A,0x0A,0x1F,0x0A,0x1F,0x0A,0x0A};
    static const uint8_t PIPE[7] = {0x04,0x04,0x04,0x04,0x04,0x04,0x04};
    static const uint8_t TILDE[7] = {0,0,0x08,0x15,0x02,0,0};
    char u = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
    switch (u) {
        case 'A': return A; case 'B': return B; case 'C': return C; case 'D': return D;
        case 'E': return E; case 'F': return F; case 'G': return G; case 'H': return H;
        case 'I': return I; case 'J': return J; case 'K': return K; case 'L': return L;
        case 'M': return M; case 'N': return N; case 'O': return O; case 'P': return P;
        case 'Q': return Q; case 'R': return R; case 'S': return S; case 'T': return T;
        case 'U': return U; case 'V': return V; case 'W': return W; case 'X': return X;
        case 'Y': return Y; case 'Z': return Z;
        case '0': return D0; case '1': return D1; case '2': return D2; case '3': return D3;
        case '4': return D4; case '5': return D5; case '6': return D6; case '7': return D7;
        case '8': return D8; case '9': return D9;
        case '.': return DOT; case ',': return COMMA; case ':': return COLON;
        case '-': return MINUS; case '+': return PLUS; case '/': return SLASH;
        case '(': return LP; case ')': return RP; case '_': return US; case '=': return EQ;
        case '[': return LB; case ']': return RB; case '!': return BANG; case '?': return QM;
        case '%': return PCT; case '*': return STAR; case '>': return GT; case '<': return LT;
        case '#': return HASH; case '|': return PIPE; case '~': return TILDE;
        default: return SPACE;
    }
}

struct Canvas {
    int w = 0;
    int h = 0;
    std::vector<uint8_t> pix;  // RGB

    Canvas() = default;
    Canvas(int width, int height, RGB bg = rgb(250, 250, 252))
        : w(width), h(height), pix(static_cast<size_t>(width) * height * 3) {
        for (int i = 0; i < w * h; ++i) {
            pix[static_cast<size_t>(i) * 3 + 0] = bg.r;
            pix[static_cast<size_t>(i) * 3 + 1] = bg.g;
            pix[static_cast<size_t>(i) * 3 + 2] = bg.b;
        }
    }

    void set(int x, int y, RGB c) {
        if (x < 0 || y < 0 || x >= w || y >= h) return;
        size_t k = (static_cast<size_t>(y) * w + x) * 3;
        pix[k] = c.r; pix[k + 1] = c.g; pix[k + 2] = c.b;
    }
    RGB get(int x, int y) const {
        if (x < 0 || y < 0 || x >= w || y >= h) return rgb(0, 0, 0);
        size_t k = (static_cast<size_t>(y) * w + x) * 3;
        return RGB{pix[k], pix[k + 1], pix[k + 2]};
    }
    void fill_rect(int x0, int y0, int x1, int y1, RGB c) {
        x0 = std::max(0, x0); y0 = std::max(0, y0);
        x1 = std::min(w - 1, x1); y1 = std::min(h - 1, y1);
        for (int y = y0; y <= y1; ++y)
            for (int x = x0; x <= x1; ++x) set(x, y, c);
    }
    void rect(int x0, int y0, int x1, int y1, RGB c, int thick = 1) {
        for (int t = 0; t < thick; ++t) {
            line(x0 - t, y0 - t, x1 + t, y0 - t, c);
            line(x0 - t, y1 + t, x1 + t, y1 + t, c);
            line(x0 - t, y0 - t, x0 - t, y1 + t, c);
            line(x1 + t, y0 - t, x1 + t, y1 + t, c);
        }
    }
    void line(int x0, int y0, int x1, int y1, RGB c, int thick = 1) {
        int dx = std::abs(x1 - x0), sx = x0 < x1 ? 1 : -1;
        int dy = -std::abs(y1 - y0), sy = y0 < y1 ? 1 : -1;
        int err = dx + dy;
        for (;;) {
            for (int ty = -thick / 2; ty <= thick / 2; ++ty)
                for (int tx = -thick / 2; tx <= thick / 2; ++tx) set(x0 + tx, y0 + ty, c);
            if (x0 == x1 && y0 == y1) break;
            int e2 = 2 * err;
            if (e2 >= dy) { err += dy; x0 += sx; }
            if (e2 <= dx) { err += dx; y0 += sy; }
        }
    }
    void triangle(int x0, int y0, int x1, int y1, int x2, int y2, RGB c) {
        int minx = std::max(0, std::min({x0, x1, x2}));
        int maxx = std::min(w - 1, std::max({x0, x1, x2}));
        int miny = std::max(0, std::min({y0, y1, y2}));
        int maxy = std::min(h - 1, std::max({y0, y1, y2}));
        auto edge = [](int ax, int ay, int bx, int by, int cx, int cy) {
            return static_cast<long long>(bx - ax) * (cy - ay) -
                   static_cast<long long>(by - ay) * (cx - ax);
        };
        long long area = edge(x0, y0, x1, y1, x2, y2);
        if (area == 0) return;
        for (int y = miny; y <= maxy; ++y) {
            for (int x = minx; x <= maxx; ++x) {
                long long w0 = edge(x1, y1, x2, y2, x, y);
                long long w1 = edge(x2, y2, x0, y0, x, y);
                long long w2 = edge(x0, y0, x1, y1, x, y);
                if ((w0 >= 0 && w1 >= 0 && w2 >= 0) || (w0 <= 0 && w1 <= 0 && w2 <= 0)) set(x, y, c);
            }
        }
    }
    int text_width(const std::string& s, int scale = 1) const {
        return static_cast<int>(s.size()) * 6 * scale;
    }
    void text(int x, int y, const std::string& s, RGB c, int scale = 1) {
        int cx = x;
        for (char ch : s) {
            const uint8_t* g = glyph_rows(ch);
            for (int row = 0; row < 7; ++row) {
                for (int col = 0; col < 5; ++col) {
                    if (g[row] & (0x10u >> col)) {
                        for (int sy = 0; sy < scale; ++sy)
                            for (int sx = 0; sx < scale; ++sx)
                                set(cx + col * scale + sx, y + row * scale + sy, c);
                    }
                }
            }
            cx += 6 * scale;
        }
    }
    void text_centered(int xc, int y, const std::string& s, RGB c, int scale = 1) {
        text(xc - text_width(s, scale) / 2, y, s, c, scale);
    }
};

// ---------------- PNG encoding (uncompressed deflate stored blocks) ----------------
inline uint32_t crc32_update(uint32_t crc, const uint8_t* data, size_t len) {
    static uint32_t table[256];
    static bool init = false;
    if (!init) {
        for (uint32_t n = 0; n < 256; ++n) {
            uint32_t c = n;
            for (int k = 0; k < 8; ++k)
                c = (c & 1) ? (0xEDB88320u ^ (c >> 1)) : (c >> 1);
            table[n] = c;
        }
        init = true;
    }
    for (size_t i = 0; i < len; ++i) crc = table[(crc ^ data[i]) & 0xFFu] ^ (crc >> 8);
    return crc;
}

inline void append_u32_be(std::vector<uint8_t>& out, uint32_t v) {
    out.push_back(static_cast<uint8_t>((v >> 24) & 0xFF));
    out.push_back(static_cast<uint8_t>((v >> 16) & 0xFF));
    out.push_back(static_cast<uint8_t>((v >> 8) & 0xFF));
    out.push_back(static_cast<uint8_t>(v & 0xFF));
}

inline void append_chunk(std::vector<uint8_t>& out, const char type[4],
                         const std::vector<uint8_t>& data) {
    append_u32_be(out, static_cast<uint32_t>(data.size()));
    size_t start = out.size();
    out.insert(out.end(), type, type + 4);
    out.insert(out.end(), data.begin(), data.end());
    uint32_t crc = crc32_update(0xFFFFFFFFu, out.data() + start, out.size() - start) ^ 0xFFFFFFFFu;
    append_u32_be(out, crc);
}

inline void write_png(const std::string& path, const Canvas& canvas) {
    std::vector<uint8_t> raw;
    raw.reserve(static_cast<size_t>(canvas.h) * (1 + canvas.w * 3));
    for (int y = 0; y < canvas.h; ++y) {
        raw.push_back(0);  // filter type none
        const uint8_t* row = canvas.pix.data() + static_cast<size_t>(y) * canvas.w * 3;
        raw.insert(raw.end(), row, row + static_cast<size_t>(canvas.w) * 3);
    }

    auto stored_zlib = [&]() {
        std::vector<uint8_t> z;
        z.push_back(0x78);
        z.push_back(0x01);
        size_t pos = 0;
        while (pos < raw.size()) {
            size_t len = std::min<size_t>(65535, raw.size() - pos);
            bool final = (pos + len == raw.size());
            z.push_back(final ? 0x01 : 0x00);
            z.push_back(static_cast<uint8_t>(len & 0xFF));
            z.push_back(static_cast<uint8_t>((len >> 8) & 0xFF));
            uint16_t nlen = static_cast<uint16_t>(~len & 0xFFFF);
            z.push_back(static_cast<uint8_t>(nlen & 0xFF));
            z.push_back(static_cast<uint8_t>((nlen >> 8) & 0xFF));
            z.insert(z.end(), raw.begin() + static_cast<std::ptrdiff_t>(pos),
                     raw.begin() + static_cast<std::ptrdiff_t>(pos + len));
            pos += len;
        }
        uint32_t a = 1, b = 0;
        for (uint8_t byte : raw) {
            a = (a + byte) % 65521u;
            b = (b + a) % 65521u;
        }
        append_u32_be(z, (b << 16) | a);
        return z;
    };
    std::vector<uint8_t> z;
#ifdef CRUCIBLE_HAS_ZLIB
    {
        uLongf bound = compressBound(static_cast<uLong>(raw.size()));
        z.resize(static_cast<size_t>(bound));
        int zrc = compress2(z.data(), &bound, raw.data(),
                            static_cast<uLong>(raw.size()), Z_DEFAULT_COMPRESSION);
        if (zrc == Z_OK) z.resize(static_cast<size_t>(bound));
        else z = stored_zlib();
    }
#else
    z = stored_zlib();
#endif

    std::vector<uint8_t> file = {0x89, 'P', 'N', 'G', '\r', '\n', 0x1A, '\n'};
    std::vector<uint8_t> ihdr;
    append_u32_be(ihdr, static_cast<uint32_t>(canvas.w));
    append_u32_be(ihdr, static_cast<uint32_t>(canvas.h));
    ihdr.push_back(8);  // bit depth
    ihdr.push_back(2);  // colour type RGB
    ihdr.push_back(0); ihdr.push_back(0); ihdr.push_back(0);
    append_chunk(file, "IHDR", ihdr);
    append_chunk(file, "IDAT", z);
    append_chunk(file, "IEND", {});

    std::FILE* f = std::fopen(path.c_str(), "wb");
    if (!f) throw std::runtime_error("png::write_png: cannot open " + path);
    std::fwrite(file.data(), 1, file.size(), f);
    std::fclose(f);
}

// Simple base64 for report HTML embedding.
inline std::string base64_encode(const std::vector<uint8_t>& data) {
    static const char* tbl = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
    std::string out;
    out.reserve((data.size() + 2) / 3 * 4);
    size_t i = 0;
    while (i + 2 < data.size()) {
        uint32_t n = (static_cast<uint32_t>(data[i]) << 16) |
                     (static_cast<uint32_t>(data[i + 1]) << 8) | data[i + 2];
        out.push_back(tbl[(n >> 18) & 63]);
        out.push_back(tbl[(n >> 12) & 63]);
        out.push_back(tbl[(n >> 6) & 63]);
        out.push_back(tbl[n & 63]);
        i += 3;
    }
    if (i < data.size()) {
        uint32_t n = static_cast<uint32_t>(data[i]) << 16;
        if (i + 1 < data.size()) n |= static_cast<uint32_t>(data[i + 1]) << 8;
        out.push_back(tbl[(n >> 18) & 63]);
        out.push_back(tbl[(n >> 12) & 63]);
        out.push_back(i + 1 < data.size() ? tbl[(n >> 6) & 63] : '=');
        out.push_back('=');
    }
    return out;
}

inline std::string base64_file(const std::string& path) {
    std::FILE* f = std::fopen(path.c_str(), "rb");
    if (!f) return "";
    std::vector<uint8_t> data;
    uint8_t buf[8192];
    size_t n;
    while ((n = std::fread(buf, 1, sizeof(buf), f)) > 0) data.insert(data.end(), buf, buf + n);
    std::fclose(f);
    return base64_encode(data);
}

}  // namespace png
