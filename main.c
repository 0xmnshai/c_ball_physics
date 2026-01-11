
#include <SDL2/SDL.h>
#include <stdbool.h>
#include <math.h>

#define SCREEN_WIDTH 800
#define SCREEN_HEIGHT 600
#define DT 0.016f
#define GRAVITY 980.0f
#define PI 3.1415926535f

#define LINEAR_DAMPING 0.98f
#define ANGULAR_DAMPING 0.95f
#define FRICTION_COEFF 0.3f

typedef struct
{
    float x, y;
    float vx, vy;
    float ax, ay;

    float radius;
    float mass;
    float restitution;

    float angle;
    float omega;
} Ball;

typedef struct
{
    float x, y;
    float vx, vy;
    float ax, ay;

    float size; // equilateral triangle size
    float mass;
    float restitution;

    float angle;
    float omega;
    float inertia;
} Triangle;

void apply_force(float *ax, float *ay, float fx, float fy, float m)
{
    *ax += fx / m;
    *ay += fy / m;
}

void integrate_ball(Ball *b)
{
    b->vx += b->ax * DT;
    b->vy += b->ay * DT;

    b->x += b->vx * DT;
    b->y += b->vy * DT;

    b->omega = b->vx / b->radius;
    b->angle += b->omega * DT;

    b->ax = b->ay = 0;

    b->vx *= LINEAR_DAMPING;
    b->vy *= LINEAR_DAMPING;
    b->omega *= ANGULAR_DAMPING;
}

void integrate_triangle(Triangle *t)
{
    t->vx += t->ax * DT;
    t->vy += t->ay * DT;

    t->x += t->vx * DT;
    t->y += t->vy * DT;

    t->angle += t->omega * DT;

    t->ax = t->ay = 0;

    t->vx *= LINEAR_DAMPING;
    t->vy *= LINEAR_DAMPING;
    t->omega *= ANGULAR_DAMPING;
}

void resolve_ball_border(Ball *b)
{
    if (b->x - b->radius < 0)
    {
        b->x = b->radius;
        b->vx *= -b->restitution;
    }
    if (b->x + b->radius > SCREEN_WIDTH)
    {
        b->x = SCREEN_WIDTH - b->radius;
        b->vx *= -b->restitution;
    }
    if (b->y - b->radius < 0)
    {
        b->y = b->radius;
        b->vy *= -b->restitution;
    }
    if (b->y + b->radius > SCREEN_HEIGHT)
    {
        b->y = SCREEN_HEIGHT - b->radius;
        b->vy *= -b->restitution;
    }
}

void resolve_triangle_border(Triangle *t)
{
    float h = t->size * sqrtf(3) / 3;
    if (t->x - h < 0)
    {
        t->x = h;
        t->vx *= -t->restitution;
        t->omega *= ANGULAR_DAMPING;
    }
    if (t->x + h > SCREEN_WIDTH)
    {
        t->x = SCREEN_WIDTH - h;
        t->vx *= -t->restitution;
        t->omega *= ANGULAR_DAMPING;
    }
    if (t->y - h < 0)
    {
        t->y = h;
        t->vy *= -t->restitution;
        t->omega *= ANGULAR_DAMPING;
    }
    if (t->y + h > SCREEN_HEIGHT)
    {
        t->y = SCREEN_HEIGHT - h;
        t->vy = 0;
        t->vx *= 0.7f;
        t->omega *= 0.7f;
    }
}

float clamp(float x, float a, float b)
{
    if (x < a)
        return a;
    if (x > b)
        return b;
    return x;
}

float dot(float ax, float ay, float bx, float by)
{
    return ax * bx + ay * by;
}

void resolve_ball_triangle(Ball *b, Triangle *t)
{
    float h = t->size * sqrtf(3) / 3;

    // Triangle vertices in world space
    float vx[3] = {0, -t->size / 2, t->size / 2};
    float vy[3] = {-h, h / 2, h / 2};
    for (int i = 0; i < 3; i++)
    {
        float x = vx[i] * cosf(t->angle) - vy[i] * sinf(t->angle) + t->x;
        float y = vx[i] * sinf(t->angle) + vy[i] * cosf(t->angle) + t->y;
        vx[i] = x;
        vy[i] = y;
    }

    bool collided = false;

    for (int i = 0; i < 3; i++)
    {
        int j = (i + 1) % 3;
        float ex = vx[j] - vx[i];
        float ey = vy[j] - vy[i];
        float bxv = b->x - vx[i];
        float byv = b->y - vy[i];
        float t_param = clamp(dot(bxv, byv, ex, ey) / dot(ex, ey, ex, ey), 0.0f, 1.0f);
        float closest_x = vx[i] + t_param * ex;
        float closest_y = vy[i] + t_param * ey;
        float dx = b->x - closest_x;
        float dy = b->y - closest_y;
        float dist = sqrtf(dx * dx + dy * dy);

        if (dist < b->radius)
        {
            float nx = dx / dist;
            float ny = dy / dist;
            float pen = b->radius - dist + 0.1f;
            b->x += nx * pen;
            b->y += ny * pen;

            float rvx = b->vx - t->vx;
            float rvy = b->vy - t->vy;
            float velAlongNormal = rvx * nx + rvy * ny;
            if (velAlongNormal > 0)
                continue;

            float e = fminf(b->restitution, t->restitution);
            float j = -(1 + e) * velAlongNormal / (1 / b->mass + 1 / t->mass);
            float ix = j * nx, iy = j * ny;
            b->vx += ix / b->mass;
            b->vy += iy / b->mass;
            t->vx -= ix / t->mass;
            t->vy -= iy / t->mass;

            // Tangential friction
            float tx = -ny, ty = nx;
            float rv_tangent = rvx * tx + rvy * ty;
            float jt = -rv_tangent / (1 / b->mass + 1 / t->mass);
            jt = fmaxf(fminf(jt, j * FRICTION_COEFF), -j * FRICTION_COEFF);
            b->vx += tx * jt / b->mass;
            b->vy += ty * jt / b->mass;
            t->vx -= tx * jt / t->mass;
            t->vy -= ty * jt / t->mass;

            float rx = closest_x - t->x;
            float ry = closest_y - t->y;
            float torque = rx * iy - ry * ix;
            t->omega += torque / t->inertia;

            float torque_friction = (rx * ty - ry * tx) * jt;
            t->omega += torque_friction / t->inertia;

            collided = true;
            break;
        }
    }

    if (!collided)
    {
        float dx = b->x - t->x;
        float dy = b->y - t->y;
        float dist = sqrtf(dx * dx + dy * dy);
        float radius_approx = t->size * 0.6f;
        if (dist < radius_approx + b->radius)
        {
            float nx = dx / dist, ny = dy / dist;
            float pen = (radius_approx + b->radius) - dist + 0.1f;
            b->x += nx * pen;
            b->y += ny * pen;
        }
    }
}

void draw_circle(SDL_Surface *s, int cx, int cy, int r, Uint32 col)
{
    Uint32 *p = s->pixels;
    for (int y = -r; y <= r; y++)
        for (int x = -r; x <= r; x++)
            if (x * x + y * y <= r * r)
            {
                int px = cx + x, py = cy + y;
                if (px >= 0 && py >= 0 && px < s->w && py < s->h)
                    p[py * s->w + px] = col;
            }
}

void draw_ball_marker(SDL_Surface *s, Ball *b)
{
    float mx = b->x + sinf(b->angle) * b->radius;
    float my = b->y - cosf(b->angle) * b->radius;
    draw_circle(s, mx, my, 3, SDL_MapRGB(s->format, 255, 0, 0));
}

void draw_triangle(SDL_Surface *s, Triangle *t, Uint32 col)
{
    Uint32 *p = s->pixels;
    float h = t->size * sqrtf(3) / 3;
    float vx[3] = {0, -t->size / 2, t->size / 2};
    float vy[3] = {-h, h / 2, h / 2};

    for (int i = 0; i < 3; i++)
        for (int j = i + 1; j < 3; j++)
        {
            int steps = 20;
            for (int k = 0; k <= steps; k++)
            {
                float fx = vx[i] + (vx[j] - vx[i]) * k / steps;
                float fy = vy[i] + (vy[j] - vy[i]) * k / steps;
                float rx = fx * cosf(t->angle) - fy * sinf(t->angle);
                float ry = fx * sinf(t->angle) + fy * cosf(t->angle);
                int px = t->x + rx, py = t->y + ry;
                if (px >= 0 && py >= 0 && px < s->w && py < s->h)
                    p[py * s->w + px] = col;
            }
        }
}

void draw_triangle_marker(SDL_Surface *s, Triangle *t)
{
    float h = t->size * sqrtf(3) / 3;
    float top_x = t->x + sinf(t->angle) * h;
    float top_y = t->y - cosf(t->angle) * h;
    draw_circle(s, top_x, top_y, 4, SDL_MapRGB(s->format, 255, 0, 0));
}

int main(void)
{
    SDL_Init(SDL_INIT_VIDEO);
    SDL_Window *w = SDL_CreateWindow("Triangle Toppling",
                                     SDL_WINDOWPOS_CENTERED, SDL_WINDOWPOS_CENTERED,
                                     SCREEN_WIDTH, SCREEN_HEIGHT, 0);
    SDL_Surface *s = SDL_GetWindowSurface(w);

    Ball ball = {200, 100, 0, 0, 0, 0, 20, 10.0f, 0.6f, 0, 0};
    // Triangle tri = {500, 450, 0, 0, 0, 0, 80, 5.0f, 0.4f, 0, 0};
    // tri.inertia = (tri.mass * tri.size * tri.size) / 12.0f;

    SDL_Event e;
    bool running = true, space_prev = false;

    while (running)
    {
        while (SDL_PollEvent(&e))
            if (e.type == SDL_QUIT)
                running = false;

        const Uint8 *k = SDL_GetKeyboardState(NULL);

        apply_force(&ball.ax, &ball.ay, 0, GRAVITY * ball.mass, ball.mass);
        // apply_force(&tri.ax, &tri.ay, 0, GRAVITY * tri.mass, tri.mass);

        if (k[SDL_SCANCODE_LEFT])
            apply_force(&ball.ax, &ball.ay, -GRAVITY * ball.mass, 0, ball.mass);
        if (k[SDL_SCANCODE_RIGHT])
            apply_force(&ball.ax, &ball.ay, GRAVITY * ball.mass, 0, ball.mass);

        bool space = k[SDL_SCANCODE_SPACE];
        if (space && !space_prev)
            ball.vy -= GRAVITY;
        space_prev = space;

        integrate_ball(&ball);
        // integrate_triangle(&tri);

        // resolve_ball_triangle(&ball, &tri);
        resolve_ball_border(&ball);
        // resolve_triangle_border(&tri);

        SDL_LockSurface(s);
        SDL_FillRect(s, NULL, 0);

        draw_circle(s, ball.x, ball.y, ball.radius, SDL_MapRGB(s->format, 0, 200, 255));
        draw_ball_marker(s, &ball);
        // draw_triangle(s, &tri, SDL_MapRGB(s->format, 255, 200, 0));
        // draw_triangle_marker(s, &tri);

        SDL_UnlockSurface(s);
        SDL_UpdateWindowSurface(w);
        SDL_Delay(16);
    }

    SDL_Quit();
    return 0;
}
