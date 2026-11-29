/* This program is licensed under the GNU Library General Public License,
 * version 2, a copy of which is included with this program (LICENCE.LGPL).
 *   
 * (c) 2002 Simon Hosie <gumboot@clear.net.nz>
 *
 *
 * A resampler
 *
 * reference:
 *     'Digital Filters', third edition, by R. W. Hamming  ISBN 0-486-65088-X
 *
 * history:
 *    2002-05-31    ready for the world (or some small section thereof)
 *
 *
 * TOOD:
 *     zero-crossing clipping in coefficient table
 */

#ifndef _RESAMPLE_H_INCLUDED
#define _RESAMPLE_H_INCLUDED

typedef float SAMPLE;

typedef struct
{
    unsigned int channels, infreq, outfreq, taps;
    float *table;
    SAMPLE *pool;

    /* dynamic bits */
    int poolfill;
    int offset;
} res_state;

typedef enum
{
    RES_END,
    RES_GAIN,    /* (double)1.0 */
    RES_CUTOFF,    /* (double)0.80 */ 
    RES_TAPS,    /* (int)45 */
    RES_BETA    /* (double)16.0 */
} res_parameter;

int res_init(res_state *state, int channels, int output_frequency,
             int input_frequency, res_parameter first_parameter, ...);
/*
 * Configure *state to resample the input frequency to the output frequency.
 * Optional filter settings are supplied as parameter/value pairs terminated
 * by RES_END.
 *
 * This function allocates memory, and requires that res_clear() be called when
 * the buffer is no longer needed.
 *
 *
 * All counts/lengths used in the following functions consider only the data in
 * a single channel, and in numbers of samples rather than bytes, even though
 * functionality will be mirrored across as many channels as specified here.
 */


int res_push_max_input(res_state const *state, size_t max_output_samples);
/*
 * Return the maximum number of input samples that may be supplied without
 * overflowing an output buffer that holds max_output_samples samples.
 */


int res_push_check(res_state const *state, size_t source_sample_count);
/*
 * Return the number of output samples produced by a res_push() call with
 * source_sample_count input samples.
 */


int res_push(res_state *state, SAMPLE **destination_channels,
             SAMPLE const **source_channels, size_t source_sample_count);
int res_push_interleaved(res_state *state, SAMPLE *destination,
                         SAMPLE const *source_samples,
                         size_t source_sample_count);
/*
 * Push source_sample_count input samples through the filter and return the
 * number of output samples produced.
 *
 * res_push(): source_channels and destination_channels each contain one
 * sample pointer per channel.
 *
 * res_push_interleaved(): source_samples and destination point to interleaved
 * audio samples.
 */


int res_drain(res_state *state, SAMPLE **destination_channels);
int res_drain_interleaved(res_state *state, SAMPLE *destination);
/*
 * Recover the remaining elements by flushing the internal pool with 0 values,
 * and storing the resulting samples.
 *
 * After either of these functions are called, *state should only re-used in a
 * final call to res_clear().
 */


void res_clear(res_state *state);
/*
 * Free allocated buffers, etc.
 */

#endif
