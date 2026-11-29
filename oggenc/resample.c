/* resample.c: see resample.h for interesting stuff */

#ifdef HAVE_CONFIG_H
#include <config.h>
#endif

#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdarg.h>
#include <assert.h>

#include "resample.h"

/* Some systems don't define this */
#ifndef M_PI
#define M_PI       3.14159265358979323846 
#endif

static int hcf(int first_frequency, int second_frequency)
{
    int common_factor = 1;

    while (~(first_frequency | second_frequency) & 1)
        first_frequency >>= 1, second_frequency >>= 1, common_factor <<= 1;

    while (first_frequency > 0)
    {
        if (~(first_frequency & second_frequency) & 1)
        {
            first_frequency >>= (~first_frequency & 1);
            second_frequency >>= (~second_frequency & 1);
        }
        else if (first_frequency < second_frequency)
            second_frequency = (second_frequency - first_frequency) >> 1;
        else
            first_frequency = (first_frequency - second_frequency) >> 1;
    }

    return second_frequency * common_factor;
}


static void filt_sinc(float *coefficients, int coefficient_count,
                      int phase_count, double cutoff_frequency,
                      double amplitude_gain, int taps_per_phase)
{
    double normalized_cutoff = cutoff_frequency / phase_count;
    int half_length, sample_offset;
    float *table_end = coefficients + coefficient_count,
        *phase_start = coefficients,
        *table_start = coefficients;

    assert(taps_per_phase <= coefficient_count);

    if ((coefficient_count & 1) == 0)
    {
        *coefficients = 0.0;
        coefficients += taps_per_phase;
        if (coefficients >= table_end)
            coefficients = ++phase_start;
        coefficient_count--;
    }

    half_length = coefficient_count / 2;
    sample_offset = -half_length;

    while (coefficient_count--)
    {
        *coefficients = (sample_offset
                         ? sin(sample_offset * M_PI * normalized_cutoff) /
                           (sample_offset * M_PI) * phase_count
                         : cutoff_frequency) * amplitude_gain;
        sample_offset++;
        coefficients += taps_per_phase;
        if (coefficients >= table_end)
            coefficients = ++phase_start;
    }
    assert(coefficients == (table_start + taps_per_phase));
}


static double bessel_i0(double value)
{
    int n = 0;
    double u = 1.0,
        s = 1.0,
        t;

    do
    {
        n += 2;
        t = value / n;
        u *= t * t;
        s += u;
    } while (u > 1e-21 * s);

    return s;
}


static void win_kaiser(float *coefficients, int coefficient_count,
                       double beta, int taps_per_phase)
{
    double bessel_beta, midpoint_squared;
    int sample_offset;
    float *table_end = coefficients + coefficient_count,
        *phase_start = coefficients,
        *table_start = coefficients;

    assert(taps_per_phase <= coefficient_count);

    if ((coefficient_count & 1) == 0)
    {
        *coefficients = 0.0;
        coefficients += taps_per_phase;
        if (coefficients >= table_end)
            coefficients = ++phase_start;
        coefficient_count--;
    }

    sample_offset = -(coefficient_count / 2);
    midpoint_squared = (double)(sample_offset - 1) * (double)(sample_offset - 1);
    bessel_beta = bessel_i0(beta);

    while (coefficient_count--)
    {
        *coefficients *= bessel_i0(beta * sqrt(1.0 -
                                ((double)sample_offset * (double)sample_offset) /
                                midpoint_squared)) / bessel_beta;
        sample_offset++;
        coefficients += taps_per_phase;
        if (coefficients >= table_end)
            coefficients = ++phase_start;
    }
    assert(coefficients == (table_start + taps_per_phase));
}


int res_init(res_state *state, int channels, int output_frequency,
             int input_frequency, res_parameter first_parameter, ...)
{
    double beta = 16.0,
        cutoff = 0.80,
        gain = 1.0;
    int taps = 45;

    int factor;

    assert(state);
    assert(channels > 0);
    assert(output_frequency > 0);
    assert(input_frequency > 0);
    assert(taps > 0);

    if (state == NULL || channels <= 0 || output_frequency <= 0 ||
        input_frequency <= 0 || taps <= 0)
        return -1;

    if (first_parameter != RES_END)
    {
        va_list argp;
        va_start(argp, first_parameter);
        do
        {
            switch (first_parameter)
            {
            case RES_GAIN:
                gain = va_arg(argp, double);
                break;

            case RES_CUTOFF:
                cutoff = va_arg(argp, double);
                assert(cutoff > 0.01 && cutoff <= 1.0);
                break;

            case RES_TAPS:
                taps = va_arg(argp, int);
                assert(taps > 2 && taps < 1000);
                break;

            case RES_BETA:
                beta = va_arg(argp, double);
                assert(beta > 2.0);
                break;
            default:
                assert(0);
                return -1;
            }
            first_parameter = va_arg(argp, res_parameter);
        } while (first_parameter != RES_END);
        va_end(argp);
    }

    factor = hcf(input_frequency, output_frequency);
    output_frequency /= factor;
    input_frequency /= factor;

    /* adjust to rational values for downsampling */
    if (output_frequency < input_frequency)
    {
        /* push the cutoff frequency down to the output frequency */
        cutoff = cutoff * output_frequency / input_frequency;

        /* compensate for the sharper roll-off requirement
         * by using a bigger hammer */
        taps = taps * input_frequency/output_frequency;
    }

    assert(taps >= ((input_frequency + output_frequency - 1) / output_frequency));

    if ((state->table = calloc(output_frequency * taps, sizeof(float))) == NULL)
        return -1;
    if ((state->pool = calloc(channels * taps, sizeof(SAMPLE))) == NULL)
    {
        free(state->table);
        state->table = NULL;
        return -1;
    }

    state->poolfill = taps / 2 + 1;
    state->channels = channels;
    state->outfreq = output_frequency;
    state->infreq = input_frequency;
    state->taps = taps;
    state->offset = 0;

    filt_sinc(state->table, output_frequency * taps, output_frequency,
              cutoff, gain, taps);
    win_kaiser(state->table, output_frequency * taps, beta, taps);

    return 0;
}


static SAMPLE sum(float const *coefficients, int tap_count,
                  SAMPLE const *source_sample, SAMPLE const *wrap_at,
                  SAMPLE const *wrap_to, int source_step)
{
    float weighted_sum = 0.0;

    while (tap_count--)
    {
        weighted_sum += *source_sample * *coefficients;

        if (source_sample == wrap_at)
            source_sample = wrap_to, source_step = 1;
        source_sample -= source_step;
        coefficients++;
    }

    return weighted_sum;
}


static int push(res_state const * const state, SAMPLE *sample_pool,
                int * const pool_fill, int * const phase_offset,
                SAMPLE *destination, int destination_step,
                SAMPLE const *source_sample, int source_step,
                size_t source_sample_count)
{
    SAMPLE * const destination_start = destination,
        *pool_write = sample_pool + *pool_fill,
        *pool_end = sample_pool + state->taps,
        *pool_rewrite = sample_pool;
    SAMPLE const *refill_source, *source_start, *source_end;
    int expected_output_count;


    assert(state);
    assert(sample_pool);
    assert(pool_fill);
    assert(phase_offset);
    assert(destination);
    assert(source_sample);

    assert(state->poolfill != -1);

    expected_output_count = res_push_check(state, source_sample_count);

    /* fill the pool before diving in */
    while (pool_write < pool_end && source_sample_count > 0)
    {
        *pool_write++ = *source_sample;
        source_sample += source_step;
        source_sample_count--;
    }

    if (source_sample_count <= 0)
        return 0;

    source_start = source_sample;
    source_end = source_sample + source_sample_count * source_step;

    while (source_sample < source_end)
    {
        *destination = sum(state->table + *phase_offset * state->taps,
                           state->taps, source_sample, source_start, pool_end,
                           source_step);
        destination += destination_step;
        *phase_offset += state->infreq;
        while (*phase_offset >= state->outfreq)
        {
            *phase_offset -= state->outfreq;
            source_sample += source_step;
        }
    }

    assert(destination == (destination_start +
                           expected_output_count * destination_step));

    /* Account for samples stepped past the supplied input while finishing
       the final output sample; those samples are treated as unavailable. */
    source_sample_count += (source_sample - source_end) / source_step;

    /* if we didn't get enough to completely replace the pool, then shift things about a bit */
    if (source_sample_count < state->taps)
    {
        refill_source = sample_pool + source_sample_count;
        while (refill_source < pool_end)
            *pool_rewrite++ = *refill_source++;

        refill_source = source_sample - source_sample_count * source_step;
    }
    else
        refill_source = source_sample - state->taps * source_step;

    /* pull in fresh pool data */
    while (refill_source < source_end)
    {
        *pool_rewrite++ = *refill_source;
        refill_source += source_step;
    }

    assert(pool_rewrite > sample_pool);
    assert(pool_rewrite <= pool_end);

    *pool_fill = pool_rewrite - sample_pool;

    return (destination - destination_start) / destination_step;
}


int res_push_max_input(res_state const * const state, size_t max_output_samples)
{
    return max_output_samples * state->infreq / state->outfreq;
}


int res_push_check(res_state const * const state, size_t source_sample_count)
{
    if (state->poolfill < state->taps)
        source_sample_count -= state->taps - state->poolfill;

    return (source_sample_count * state->outfreq - state->offset +
            state->infreq - 1) / state->infreq;
}


int res_push(res_state *state, SAMPLE **destination_channels,
             SAMPLE const **source_channels, size_t source_sample_count)
{
    int samples_written = -1, pool_fill = -1, phase_offset = -1, channel_index;

    assert(state);
    assert(destination_channels);
    assert(source_channels);
    assert(state->poolfill >= 0);

    for (channel_index = 0; channel_index < state->channels; channel_index++)
    {
        pool_fill = state->poolfill;
        phase_offset = state->offset;
        samples_written = push(state, state->pool + channel_index * state->taps,
                               &pool_fill, &phase_offset,
                               destination_channels[channel_index], 1,
                               source_channels[channel_index], 1,
                               source_sample_count);
    }

    state->poolfill = pool_fill;
    state->offset = phase_offset;

    return samples_written;
}


int res_push_interleaved(res_state *state, SAMPLE *destination,
                         SAMPLE const *source_samples,
                         size_t source_sample_count)
{
    int samples_written = -1, pool_fill = -1, phase_offset = -1, channel_index;

    assert(state);
    assert(destination);
    assert(source_samples);
    assert(state->poolfill >= 0);

    for (channel_index = 0; channel_index < state->channels; channel_index++)
    {
        pool_fill = state->poolfill;
        phase_offset = state->offset;
        samples_written = push(state, state->pool + channel_index * state->taps,
                               &pool_fill, &phase_offset,
                               destination + channel_index, state->channels,
                               source_samples + channel_index, state->channels,
                               source_sample_count);
    }

    state->poolfill = pool_fill;
    state->offset = phase_offset;

    return samples_written;
}


int res_drain(res_state *state, SAMPLE **destination_channels)
{
    SAMPLE *tail;
    int samples_written = -1, pool_fill = -1, phase_offset = -1, channel_index;

    assert(state);
    assert(destination_channels);
    assert(state->poolfill >= 0);

    if ((tail = calloc(state->taps, sizeof(SAMPLE))) == NULL)
        return -1;

    for (channel_index = 0; channel_index < state->channels; channel_index++)
    {
        pool_fill = state->poolfill;
        phase_offset = state->offset;
        samples_written = push(state, state->pool + channel_index * state->taps,
                               &pool_fill, &phase_offset,
                               destination_channels[channel_index], 1,
                               tail, 1, state->taps / 2 - 1);
    }

    free(tail);

    state->poolfill = -1;

    return samples_written;
}


int res_drain_interleaved(res_state *state, SAMPLE *destination)
{
    SAMPLE *tail;
    int samples_written = -1, pool_fill = -1, phase_offset = -1, channel_index;

    assert(state);
    assert(destination);
    assert(state->poolfill >= 0);

    if ((tail = calloc(state->taps, sizeof(SAMPLE))) == NULL)
        return -1;

    for (channel_index = 0; channel_index < state->channels; channel_index++)
    {
        pool_fill = state->poolfill;
        phase_offset = state->offset;
        samples_written = push(state, state->pool + channel_index * state->taps,
                               &pool_fill, &phase_offset,
                               destination + channel_index, state->channels,
                               tail, 1, state->taps / 2 - 1);
    }

    free(tail);

    state->poolfill = -1;

    return samples_written;
}


void res_clear(res_state *state)
{
    assert(state);
    assert(state->table);
    assert(state->pool);

    free(state->table);
    free(state->pool);
    memset(state, 0, sizeof(*state));
}
