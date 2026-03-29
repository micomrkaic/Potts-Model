#define _GNU_SOURCE
/*
 * potts.c — 2-D q-state Potts Model Simulation
 *
 * Physics  : Square-lattice ferromagnetic Potts model with periodic
 *            boundary conditions.  Two Monte Carlo algorithms:
 *              • Metropolis single-spin-flip (default)
 *              • Wolff single-cluster flip (W key)
 *
 *            Hamiltonian: H = -J Σ δ(sᵢ, sⱼ)   sᵢ ∈ {0,1,...,q-1}
 *
 *            For q=2: equivalent to Ising model (2nd order transition).
 *            For q=3,4: 2nd order transition (exactly solvable in 2D).
 *            For q≥5: 1st order transition (latent heat, phase coexistence).
 *
 *            Critical temperatures (exact, 2D square lattice):
 *              k_B T_c = J / ln(1 + √q)
 *            For q=2: T_c ≈ 2.2692  (Onsager / matches Ising)
 *            For q=3: T_c ≈ 0.9950
 *            For q=5: T_c ≈ 0.8514  (1st order)
 *
 * Units    : J = k_B = 1.
 *
 * Keys     : Q/Esc   quit
 *            W       toggle Wolff / Metropolis
 *            H       hot start
 *            C       cold start (all state 0)
 *            R       reset accumulators
 *            T / ↑↓  temperature up/down
 *            +/-     sweeps per frame
 *            [ / ]   decrease / increase q  (2..9)
 *            V       record MP4 via ffmpeg
 *
 * Compile  : gcc -O3 -std=c17 potts.c -o potts \
 *                $(pkg-config --cflags --libs sdl2 SDL2_ttf) -lm
 */

#include <SDL2/SDL.h>
#include <SDL2/SDL_ttf.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

/* ── tuneable constants ──────────────────────────────────────────────────── */
#define L        512
#define N        ((L)*(L))
#define J        1.0
#define Q_MIN    2
#define Q_MAX    9
#define Q_INIT   3

#define WIN_W    1300
#define WIN_H    800
#define PANEL_W  340
#define SIM_W    (WIN_W - PANEL_W)

#define STATS_BUF   2000
#define PLOT_H_PX   80
#define PLOT_W_PX   (PANEL_W - 24)

/* ── lattice ─────────────────────────────────────────────────────────────── */
static uint8_t  spin[N];
static uint32_t pixels[N];

/* ── colour palette: single hue, q brightness shades ────────────────────── */
/* SDL_PIXELFORMAT_BGRA32 on little-endian: memory [B][G][R][A],
   packed uint32 = 0xAARRGGBB                                                */
static uint32_t state_color[Q_MAX];

/* P key cycles through these hues */
static const float PALETTE_HUES[] = {
    200.0f,  /* steel blue (default) */
    120.0f,  /* green                */
    30.0f,   /* amber                */
    0.0f,    /* red                  */
    280.0f,  /* violet               */
    180.0f,  /* cyan                 */
};
#define N_PALETTE_HUES ((int)(sizeof(PALETTE_HUES)/sizeof(PALETTE_HUES[0])))
static int palette_hue_idx = 0;

static uint32_t hsv_to_sdl_bgra(float h, float s, float v) {
    float c = v * s;
    float x = c * (1.0f - fabsf(fmodf(h / 60.0f, 2.0f) - 1.0f));
    float m = v - c;
    float r, g, b;
    if      (h <  60) { r=c; g=x; b=0; }
    else if (h < 120) { r=x; g=c; b=0; }
    else if (h < 180) { r=0; g=c; b=x; }
    else if (h < 240) { r=0; g=x; b=c; }
    else if (h < 300) { r=x; g=0; b=c; }
    else              { r=c; g=0; b=x; }
    uint8_t R = (uint8_t)((r+m)*255.0f);
    uint8_t G = (uint8_t)((g+m)*255.0f);
    uint8_t B = (uint8_t)((b+m)*255.0f);
    return (0xFFu<<24)|((uint32_t)R<<16)|((uint32_t)G<<8)|(uint32_t)B;
}

/* Single hue, brightness evenly spread 0.20 (dark) to 0.95 (bright) */
static void build_palette(int q) {
    float h = PALETTE_HUES[palette_hue_idx];
    for (int s = 0; s < q; s++) {
        float v = 0.20f + 0.75f * (float)s / (float)(q > 1 ? q-1 : 1);
        state_color[s] = hsv_to_sdl_bgra(h, 0.85f, v);
    }
}

/* ── fast xorshift RNG ───────────────────────────────────────────────────── */
static uint32_t rng_state = 123456789u;
static inline uint32_t rng_u32(void) {
    rng_state ^= rng_state << 13;
    rng_state ^= rng_state >> 17;
    rng_state ^= rng_state << 5;
    return rng_state;
}
static inline double rng_double(void) {
    return (rng_u32() >> 1) * (1.0 / 2147483648.0);
}

/* ── inline helpers ──────────────────────────────────────────────────────── */
static inline int idx(int i, int j) { return i*L + j; }
static inline int pbc(int x)        { return (x+L) % L; }

/* ── critical temperature ────────────────────────────────────────────────── */
static double potts_tc(int q) {
    return J / log(1.0 + sqrt((double)q));
}

/* ── Boltzmann table ─────────────────────────────────────────────────────── */
/*
 * Propose s→s'.  Energy change from the 4 neighbors:
 *   dE = J * (n_same_old - n_same_new)
 * where n_same_old = #{nb : nb==s}, n_same_new = #{nb : nb==s'}.
 * dE_units = n_same_old - n_same_new ∈ {-4..4}.
 * We store exp(-J * dE_units / T) for dE_units > 0; 1.0 otherwise.
 */
static double boltz[9]; /* index = dE_units + 4 */

static void build_boltz(double T) {
    for (int k = 0; k < 9; k++) {
        double dE = (k - 4) * J;
        boltz[k] = (dE <= 0.0) ? 1.0 : exp(-dE / T);
    }
}
static inline double boltz_prob(int dE_units) {
    return boltz[dE_units + 4];
}

/* ── simulation state ────────────────────────────────────────────────────── */
typedef struct {
    double T, tc;
    int    q;

    double order;   /* Potts order parameter φ = (q*n_max/N - 1)/(q-1) */
    double energy;  /* energy per spin                                   */

    double acc_o, acc_o2, acc_e, acc_e2;
    long   acc_n;

    double chi, Cv, mean_o, mean_e;

    float  hist_o[STATS_BUF];
    float  hist_e[STATS_BUF];
    float  hist_chi[STATS_BUF];
    float  hist_Cv[STATS_BUF];
    int    hist_head, hist_count;

    long   total_sweeps;
    int    use_wolff;
    int    sweeps_per_frame;
} Sim;

static void lattice_init(double T, double tc, int q) {
    if (T > tc)
        for (int i = 0; i < N; i++)
            spin[i] = (uint8_t)(rng_u32() % (unsigned)q);
    else
        memset(spin, 0, N);
}

static void sim_reset_accumulators(Sim *s) {
    s->acc_o = s->acc_o2 = s->acc_e = s->acc_e2 = 0.0;
    s->acc_n = 0;
    s->chi = s->Cv = 0.0;
}

static Sim sim_init(double T, int q) {
    Sim s;
    memset(&s, 0, sizeof(s));
    s.T  = T;
    s.q  = q;
    s.tc = potts_tc(q);
    s.sweeps_per_frame = 4;
    lattice_init(T, s.tc, q);
    sim_reset_accumulators(&s);
    build_boltz(T);
    build_palette(q);
    return s;
}

/* ── order parameter & energy measurement ────────────────────────────────── */
static double potts_order_param(int q) {
    long count[Q_MAX] = {0};
    for (int i = 0; i < N; i++) count[spin[i]]++;
    long nmax = 0;
    for (int s = 0; s < q; s++) if (count[s] > nmax) nmax = count[s];
    return ((double)q * nmax / N - 1.0) / (q - 1);
}

static void measure(Sim *s) {
    long same = 0;
    for (int i = 0; i < L; i++)
        for (int j = 0; j < L; j++) {
            uint8_t si = spin[idx(i,j)];
            same += (spin[idx(pbc(i+1),j)] == si);
            same += (spin[idx(i,pbc(j+1))] == si);
        }
    s->energy = -J * (double)same / N;
    s->order  = potts_order_param(s->q);

    s->acc_o  += s->order;
    s->acc_o2 += s->order * s->order;
    s->acc_e  += s->energy;
    s->acc_e2 += s->energy * s->energy;
    s->acc_n  += 1;

    if (s->acc_n > 1) {
        double inv = 1.0 / s->acc_n;
        double mo  = s->acc_o  * inv;
        double mo2 = s->acc_o2 * inv;
        double ee  = s->acc_e  * inv;
        double ee2 = s->acc_e2 * inv;
        s->mean_o = mo;
        s->mean_e = ee;
        s->chi    = N * (mo2 - mo*mo) / s->T;
        s->Cv     = N * (ee2 - ee*ee) / (s->T * s->T);
    }

    int h = s->hist_head;
    s->hist_o[h]   = (float)s->order;
    s->hist_e[h]   = (float)s->energy;
    s->hist_chi[h] = (float)s->chi;
    s->hist_Cv[h]  = (float)s->Cv;
    s->hist_head = (h+1) % STATS_BUF;
    if (s->hist_count < STATS_BUF) s->hist_count++;
}

/* ── Metropolis ──────────────────────────────────────────────────────────── */
static void metropolis_sweep(int q) {
    for (int k = 0; k < N; k++) {
        int i = (int)(rng_u32() % L);
        int j = (int)(rng_u32() % L);
        int s = spin[idx(i,j)];

        int n_old = (spin[idx(pbc(i-1),j)] == s)
                  + (spin[idx(pbc(i+1),j)] == s)
                  + (spin[idx(i,pbc(j-1))] == s)
                  + (spin[idx(i,pbc(j+1))] == s);

        /* propose s' != s uniformly from {0..q-1} \ {s} */
        int sp = (int)(rng_u32() % (unsigned)(q-1));
        if (sp >= s) sp++;

        int n_new = (spin[idx(pbc(i-1),j)] == sp)
                  + (spin[idx(pbc(i+1),j)] == sp)
                  + (spin[idx(i,pbc(j-1))] == sp)
                  + (spin[idx(i,pbc(j+1))] == sp);

        double p = boltz_prob(n_old - n_new); /* dE_units = n_old - n_new */
        if (p >= 1.0 || rng_double() < p)
            spin[idx(i,j)] = (uint8_t)sp;
    }
}

/* ── Wolff cluster ───────────────────────────────────────────────────────── */
static int wolff_stack[N];

static void wolff_step(double T, int q) {
    int si0 = (int)(rng_u32() % L);
    int sj0 = (int)(rng_u32() % L);
    uint8_t s0 = spin[idx(si0,sj0)];

    /* flip cluster to a different state chosen uniformly */
    int snew = (int)(rng_u32() % (unsigned)(q-1));
    if (snew >= (int)s0) snew++;

    double p_add = 1.0 - exp(-J / T);

    static uint32_t mark[N];
    static uint32_t gen = 0;
    gen++;

    int top  = 0;
    int seed = idx(si0, sj0);
    wolff_stack[top++] = seed;
    mark[seed] = gen;
    spin[seed]  = (uint8_t)snew;

    while (top > 0) {
        int cur = wolff_stack[--top];
        int ci = cur / L, cj = cur % L;
        int nb[4] = {
            idx(pbc(ci-1),cj), idx(pbc(ci+1),cj),
            idx(ci,pbc(cj-1)), idx(ci,pbc(cj+1))
        };
        for (int k = 0; k < 4; k++) {
            if (mark[nb[k]] != gen && spin[nb[k]] == s0) {
                if (rng_double() < p_add) {
                    mark[nb[k]]  = gen;
                    spin[nb[k]]  = (uint8_t)snew;
                    wolff_stack[top++] = nb[k];
                }
            }
        }
    }
}

/* ── pixel buffer ────────────────────────────────────────────────────────── */
static void update_pixels(void) {
    for (int k = 0; k < N; k++)
        pixels[k] = state_color[spin[k]];
}

/* ── SDL helpers ─────────────────────────────────────────────────────────── */
static void set_color(SDL_Renderer *r, uint8_t R, uint8_t G, uint8_t B, uint8_t A) {
    SDL_SetRenderDrawColor(r, R, G, B, A);
}
static void fill_rect(SDL_Renderer *r, int x, int y, int w, int h) {
    SDL_Rect rc={x,y,w,h}; SDL_RenderFillRect(r,&rc);
}
static void draw_text(SDL_Renderer *rend, TTF_Font *font, const char *text,
                      int x, int y, uint8_t R, uint8_t G, uint8_t B) {
    SDL_Color col = {R,G,B,255};
    SDL_Surface *surf = TTF_RenderUTF8_Blended(font, text, col);
    if (!surf) return;
    SDL_Texture *tex = SDL_CreateTextureFromSurface(rend, surf);
    if (tex) {
        SDL_Rect dst={x,y,surf->w,surf->h};
        SDL_RenderCopy(rend,tex,NULL,&dst);
        SDL_DestroyTexture(tex);
    }
    SDL_FreeSurface(surf);
}

/* ── mini line-plot ──────────────────────────────────────────────────────── */
static void draw_plot(SDL_Renderer *rend, const float *buf, int head, int count,
                      int x0, int y0, int pw, int ph,
                      float vmin, float vmax,
                      uint8_t R, uint8_t G, uint8_t B,
                      const char *label, TTF_Font *font) {
    set_color(rend,15,15,25,255); fill_rect(rend,x0,y0,pw,ph);
    set_color(rend,50,50,70,255);
    SDL_Rect brd={x0,y0,pw,ph}; SDL_RenderDrawRect(rend,&brd);
    if (count < 2) return;
    set_color(rend,R,G,B,220);
    float px_=0,py_=0;
    for (int k=0;k<count&&k<pw;k++) {
        int ri = ((head-count+k)+STATS_BUF)%STATS_BUF;
        float v=buf[ri];
        float fx=x0+(float)k*pw/(count>pw?count:pw);
        float norm=(vmax>vmin)?(v-vmin)/(vmax-vmin):0.5f;
        if(norm<0) norm=0;
        if(norm>1) norm=1;
        float fy=y0+ph-norm*ph;
        if(k>0) SDL_RenderDrawLineF(rend,px_,py_,fx,fy);
        px_=fx; py_=fy;
    }
    if(font) draw_text(rend,font,label,x0+3,y0+2,R,G,B);
}

/* ── colour swatches ─────────────────────────────────────────────────────── */
static void draw_legend(SDL_Renderer *rend, TTF_Font *font, int q, int x0, int y) {
    draw_text(rend,font,"States:",x0,y,160,160,160);
    y+=14;
    for (int s=0;s<q;s++) {
        uint32_t c=state_color[s];
        uint8_t R=(c>>16)&0xFF, G=(c>>8)&0xFF, B=c&0xFF;
        set_color(rend,R,G,B,255);
        fill_rect(rend, x0+(s%5)*28, y+(s/5)*14, 22, 10);
    }
}

/* ── info panel ──────────────────────────────────────────────────────────── */
static void draw_panel(SDL_Renderer *rend, TTF_Font *font_lg, TTF_Font *font_sm,
                       const Sim *s, int recording, int rec_frames) {
    int px0 = SIM_W+8;
    set_color(rend,12,12,22,255); fill_rect(rend,SIM_W,0,PANEL_W,WIN_H);
    set_color(rend,55,55,80,255);
    SDL_RenderDrawLine(rend,SIM_W,0,SIM_W,WIN_H);

    char buf[128];
    snprintf(buf,sizeof(buf),"2D Potts Model  (q = %d)",s->q);
    draw_text(rend,font_lg,buf,px0,6,200,180,255);

    int y=28;

    const char *order_str =
        (s->q<=2) ? "2nd order (Ising equiv.)" :
        (s->q<=4) ? "2nd order transition"     :
                    "1st order transition";
    draw_text(rend,font_sm,order_str,px0,y,
              s->q>=5?255:100, s->q>=5?160:220, s->q>=5?60:100);
    y+=16;

    snprintf(buf,sizeof(buf),"T = %.4f J/k\xe2\x82\x99",s->T);
    draw_text(rend,font_sm,buf,px0,y,255,255,200); y+=16;

    snprintf(buf,sizeof(buf),"T\xe2\x82\x9c = %.4f  (T/T\xe2\x82\x9c = %.3f)",
             s->tc, s->T/s->tc);
    int cr=180,cg=180,cb=100;
    if(fabs(s->T-s->tc)<0.03){cr=255;cg=100;cb=50;}
    draw_text(rend,font_sm,buf,px0,y,cr,cg,cb); y+=16;

    const char *phase=(s->T<s->tc)?"Ordered (ferromagnetic)"
                                   :"Disordered (paramagnetic)";
    draw_text(rend,font_sm,phase,px0,y,
              s->T<s->tc?100:180, s->T<s->tc?220:140, s->T<s->tc?100:180);
    y+=18;

    /* temperature bar: range 0..2*Tc so slider is useful near transition */
    double Tmax=2.0*s->tc; int bw=PANEL_W-20, bx=SIM_W+10;
    set_color(rend,40,40,60,255); fill_rect(rend,bx,y,bw,8);
    int fill=(int)(s->T/Tmax*bw); if(fill>bw)fill=bw;
    set_color(rend,100,180,255,255); fill_rect(rend,bx,y,fill,8);
    int tcx=bx+(int)(s->tc/Tmax*bw);
    set_color(rend,255,150,50,255);
    SDL_RenderDrawLine(rend,tcx,y-2,tcx,y+10); y+=18;

    snprintf(buf,sizeof(buf),"Algorithm: %s",
             s->use_wolff?"Wolff cluster":"Metropolis");
    draw_text(rend,font_sm,buf,px0,y,160,200,160); y+=15;
    snprintf(buf,sizeof(buf),"Sweeps/frame: %d   Total: %ld",
             s->sweeps_per_frame,s->total_sweeps);
    draw_text(rend,font_sm,buf,px0,y,120,120,140); y+=15;
    snprintf(buf,sizeof(buf),"Samples: %ld",s->acc_n);
    draw_text(rend,font_sm,buf,px0,y,120,120,140); y+=18;

    set_color(rend,50,50,75,255);
    SDL_RenderDrawLine(rend,SIM_W+4,y,WIN_W-4,y); y+=8;

    struct{const char*n;double v;uint8_t r,g,b;}obs[]={
        {"\xcf\x86  (order param)",  s->order,  220,220,255},
        {"\xe2\x9f\xa8\xcf\x86\xe2\x9f\xa9",        s->mean_o, 180,180,220},
        {"e  (energy/spin)",  s->energy, 255,200,150},
        {"\xe2\x9f\xa8""e\xe2\x9f\xa9",              s->mean_e, 220,170,120},
        {"\xcf\x87  (susceptibility)",s->chi,   150,255,200},
        {"Cv (specific heat)", s->Cv,    255,150,200},
    };
    for(int k=0;k<6;k++){
        snprintf(buf,sizeof(buf),"%-22s %8.5f",obs[k].n,obs[k].v);
        draw_text(rend,font_sm,buf,px0,y,obs[k].r,obs[k].g,obs[k].b); y+=15;
    }
    y+=4;

    set_color(rend,50,50,75,255);
    SDL_RenderDrawLine(rend,SIM_W+4,y,WIN_W-4,y); y+=6;
    draw_legend(rend,font_sm,s->q,px0,y);
    y += 14*((s->q+4)/5) + 10;

    set_color(rend,50,50,75,255);
    SDL_RenderDrawLine(rend,SIM_W+4,y,WIN_W-4,y); y+=6;

    int pw=PLOT_W_PX,ph=PLOT_H_PX,px_=SIM_W+8;
    draw_plot(rend,s->hist_o,s->hist_head,s->hist_count,
              px_,y,pw,ph,0.0f,1.0f,180,180,255,"\xcf\x86 order",font_sm);
    y+=ph+6;
    draw_plot(rend,s->hist_e,s->hist_head,s->hist_count,
              px_,y,pw,ph,-2.0f,0.2f,255,180,100,"energy/spin",font_sm);
    y+=ph+6;
    draw_plot(rend,s->hist_chi,s->hist_head,s->hist_count,
              px_,y,pw,ph,0.0f,fmaxf(1.0f,(float)(s->chi*1.2f)),
              100,255,180,"\xcf\x87",font_sm);
    y+=ph+8;

    set_color(rend,50,50,75,255);
    SDL_RenderDrawLine(rend,SIM_W+4,y,WIN_W-4,y); y+=6;
    draw_text(rend,font_sm,"Controls",px0,y,160,160,100); y+=14;
    const char *lines[]={
        "Scroll/T\xe2\x86\x91\xe2\x86\x93  \xe2\x80\x93 temperature",
        "+/-    \xe2\x80\x93 sweeps per frame",
        "[ / ]  \xe2\x80\x93 decrease / increase q",
        "P      \xe2\x80\x93 cycle colour palette",
        "W      \xe2\x80\x93 toggle Wolff/Metropolis",
        "H/C    \xe2\x80\x93 hot / cold start",
        "R      \xe2\x80\x93 reset accumulators",
        "V      \xe2\x80\x93 record video",
        "Q/Esc  \xe2\x80\x93 quit",
    };
    for(int k=0;k<8;k++){
        draw_text(rend,font_sm,lines[k],px0,y,120,120,140); y+=13;
    }

    if(recording){
        uint32_t ms=SDL_GetTicks();
        if((ms/500)%2==0){
            set_color(rend,220,30,30,255);
            SDL_Rect dot={WIN_W-22,8,14,14};
            SDL_RenderFillRect(rend,&dot);
        }
        snprintf(buf,sizeof(buf),"REC %ds",rec_frames/60);
        draw_text(rend,font_sm,buf,WIN_W-80,8,220,30,30);
    }
}

/* ── main ────────────────────────────────────────────────────────────────── */
int main(void) {
    srand((unsigned)time(NULL));
    rng_state = (uint32_t)time(NULL) ^ 0xdeadbeef;

    if(SDL_Init(SDL_INIT_VIDEO)<0){
        fprintf(stderr,"SDL_Init: %s\n",SDL_GetError()); return 1;
    }
    if(TTF_Init()<0){
        fprintf(stderr,"TTF_Init: %s\n",TTF_GetError()); return 1;
    }

    SDL_Window *win = SDL_CreateWindow(
        "2D Potts Model",
        SDL_WINDOWPOS_CENTERED,SDL_WINDOWPOS_CENTERED,
        WIN_W,WIN_H, SDL_WINDOW_SHOWN|SDL_WINDOW_RESIZABLE);
    SDL_Renderer *rend = SDL_CreateRenderer(
        win,-1,SDL_RENDERER_ACCELERATED|SDL_RENDERER_PRESENTVSYNC);
    if(!win||!rend){
        fprintf(stderr,"Window/Renderer: %s\n",SDL_GetError()); return 1;
    }

    SDL_Texture *lattice_tex = SDL_CreateTexture(
        rend,SDL_PIXELFORMAT_BGRA32,SDL_TEXTUREACCESS_STREAMING,L,L);
    if(!lattice_tex){
        fprintf(stderr,"Texture: %s\n",SDL_GetError()); return 1;
    }

    const char *font_paths[]={
        "/System/Library/Fonts/Supplemental/Arial.ttf",
        "/System/Library/Fonts/Helvetica.ttc",
        "/Library/Fonts/Arial.ttf",
        "/opt/homebrew/share/fonts/dejavu/DejaVuSans.ttf",
        "/usr/local/share/fonts/dejavu/DejaVuSans.ttf",
        "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf",
        "/usr/share/fonts/truetype/liberation/LiberationSans-Regular.ttf",
        "/usr/share/fonts/truetype/ubuntu/Ubuntu-R.ttf",
        "/usr/share/fonts/TTF/DejaVuSans.ttf",
        NULL
    };
    TTF_Font *font_lg=NULL, *font_sm=NULL;
    for(int i=0;font_paths[i];i++){
        font_lg=TTF_OpenFont(font_paths[i],15);
        font_sm=TTF_OpenFont(font_paths[i],12);
        if(font_lg&&font_sm) break;
        if(font_lg){TTF_CloseFont(font_lg);font_lg=NULL;}
        if(font_sm){TTF_CloseFont(font_sm);font_sm=NULL;}
    }
    if(!font_lg||!font_sm){
        const char *env=getenv("ISING_FONT");
        if(env){font_lg=TTF_OpenFont(env,15);font_sm=TTF_OpenFont(env,12);}
        if(!font_lg||!font_sm){
            fprintf(stderr,"No TTF font. Set ISING_FONT=/path/to/font.ttf\n");
            return 1;
        }
    }

    static Sim sim;
    sim = sim_init(potts_tc(Q_INIT)*1.5, Q_INIT);

    FILE    *ffmpeg_pipe=NULL;
    uint8_t *pixel_buf=NULL;
    int      recording=0, rec_frames=0;

    SDL_SetRenderDrawBlendMode(rend,SDL_BLENDMODE_BLEND);
    int running=1;
    SDL_Event ev;
    Uint32 last_ticks=SDL_GetTicks();

    while(running){
        while(SDL_PollEvent(&ev)){
            if(ev.type==SDL_QUIT) running=0;
            if(ev.type==SDL_KEYDOWN){
                switch(ev.key.keysym.sym){
                case SDLK_ESCAPE: case SDLK_q: running=0; break;

                case SDLK_PLUS: case SDLK_EQUALS:
                    if(++sim.sweeps_per_frame>200) sim.sweeps_per_frame=200;
                    break;
                case SDLK_MINUS:
                    if(--sim.sweeps_per_frame<1) sim.sweeps_per_frame=1;
                    break;

                case SDLK_LEFTBRACKET:
                    if(sim.q>Q_MIN){
                        sim.q--; sim.tc=potts_tc(sim.q);
                        if(sim.T>2.0*sim.tc) sim.T=2.0*sim.tc;
                        build_boltz(sim.T);
                        build_palette(sim.q);
                        lattice_init(sim.T,sim.tc,sim.q);
                        sim_reset_accumulators(&sim);
                    } break;
                case SDLK_RIGHTBRACKET:
                    if(sim.q<Q_MAX){
                        sim.q++; sim.tc=potts_tc(sim.q);
                        if(sim.T>2.0*sim.tc) sim.T=2.0*sim.tc;
                        build_boltz(sim.T);
                        build_palette(sim.q);
                        lattice_init(sim.T,sim.tc,sim.q);
                        sim_reset_accumulators(&sim);
                    } break;

                case SDLK_p:
                    palette_hue_idx = (palette_hue_idx+1) % N_PALETTE_HUES;
                    build_palette(sim.q);
                    break;

                case SDLK_w:
                    sim.use_wolff^=1; sim_reset_accumulators(&sim); break;

                case SDLK_h:
                    for(int i=0;i<N;i++)
                        spin[i]=(uint8_t)(rng_u32()%(unsigned)sim.q);
                    sim_reset_accumulators(&sim); break;
                case SDLK_c:
                    memset(spin,0,N); sim_reset_accumulators(&sim); break;
                case SDLK_r:
                    sim_reset_accumulators(&sim); break;

                case SDLK_UP: case SDLK_t:
                    sim.T+=0.05; if(sim.T>2.0*sim.tc)sim.T=2.0*sim.tc;
                    build_boltz(sim.T); sim_reset_accumulators(&sim); break;
                case SDLK_DOWN:
                    sim.T-=0.05; if(sim.T<0.05)sim.T=0.05;
                    build_boltz(sim.T); sim_reset_accumulators(&sim); break;

                case SDLK_v:{
                    if(!recording){
                        time_t t=time(NULL);
                        struct tm *tm_info=localtime(&t);
                        char fname[64];
                        strftime(fname,sizeof(fname),"potts_%Y%m%d_%H%M%S.mp4",tm_info);
                        char cmd[256];
                        snprintf(cmd,sizeof(cmd),
                            "ffmpeg -y -f rawvideo -pixel_format bgra "
                            "-video_size %dx%d -framerate 60 -i pipe:0 "
                            "-c:v libx264 -preset fast -crf 18 "
                            "-pix_fmt yuv420p %s",WIN_W,WIN_H,fname);
                        ffmpeg_pipe=popen(cmd,"w");
                        if(ffmpeg_pipe){
                            pixel_buf=malloc(WIN_W*WIN_H*4);
                            recording=1; rec_frames=0;
                            SDL_Log("Recording: %s",fname);
                        }
                    } else {
                        recording=0;
                        free(pixel_buf); pixel_buf=NULL;
                        pclose(ffmpeg_pipe); ffmpeg_pipe=NULL;
                        SDL_Log("Recording stopped (%d frames)",rec_frames);
                    }
                } break;
                }
            }
            if(ev.type==SDL_MOUSEWHEEL){
                double dT=(ev.wheel.y>0)?0.05:-0.05;
                sim.T+=dT;
                if(sim.T<0.05)sim.T=0.05;
                if(sim.T>2.0*sim.tc)sim.T=2.0*sim.tc;
                build_boltz(sim.T); sim_reset_accumulators(&sim);
            }
        }

        for(int sw=0;sw<sim.sweeps_per_frame;sw++){
            if(sim.use_wolff) wolff_step(sim.T,sim.q);
            else              metropolis_sweep(sim.q);
            sim.total_sweeps++;
        }
        measure(&sim);

        update_pixels();
        SDL_UpdateTexture(lattice_tex,NULL,pixels,L*4);
        set_color(rend,5,5,12,255);
        SDL_RenderClear(rend);
        SDL_Rect dst={0,0,SIM_W,WIN_H};
        SDL_RenderCopy(rend,lattice_tex,NULL,&dst);

        {
            char tbuf[64];
            snprintf(tbuf,sizeof(tbuf),"L=%d  q=%d  T_c=%.4f",L,sim.q,sim.tc);
            draw_text(rend,font_sm,tbuf,6,6,180,180,100);
            snprintf(tbuf,sizeof(tbuf),"%s  %d sw/fr",
                     sim.use_wolff?"Wolff":"Metropolis",sim.sweeps_per_frame);
            draw_text(rend,font_sm,tbuf,6,20,140,140,160);
        }
        {
            Uint32 now=SDL_GetTicks();
            double fps=1000.0/(now-last_ticks+1);
            last_ticks=now;
            char fbuf[32];
            snprintf(fbuf,sizeof(fbuf),"%.0f fps",fps);
            draw_text(rend,font_sm,fbuf,SIM_W-60,WIN_H-18,80,80,100);
        }

        draw_panel(rend,font_lg,font_sm,&sim,recording,rec_frames);
        SDL_RenderPresent(rend);

        if(recording&&ffmpeg_pipe&&pixel_buf){
            SDL_RenderReadPixels(rend,NULL,SDL_PIXELFORMAT_BGRA32,
                                 pixel_buf,WIN_W*4);
            fwrite(pixel_buf,4,WIN_W*WIN_H,ffmpeg_pipe);
            rec_frames++;
        }
    }

    if(recording&&ffmpeg_pipe) pclose(ffmpeg_pipe);
    free(pixel_buf);
    TTF_CloseFont(font_lg); TTF_CloseFont(font_sm);
    TTF_Quit();
    SDL_DestroyTexture(lattice_tex);
    SDL_DestroyRenderer(rend);
    SDL_DestroyWindow(win);
    SDL_Quit();
    return 0;
}
