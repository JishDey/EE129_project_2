""" imports nescessary for functionality """
import random
import matplotlib.pyplot as plt
import numpy as np
rng = random.Random(742)
from scipy.fft import rfft, rfftfreq

def make_nrzl(bits): # function to generate NRZ-L signal from bits
    nrzl_signal = []
    time = 0
    bit_index = 0
    while(bit_index < len(bits)): # loop through each bit and generate the corresponding signal level
        nrzl_signal.append([time,1] if bits[bit_index] == 1 else [time,-1]) # append the signal level to the list
        time+=1/16
        if(time % 1 == 0): # increment the bit index after every 16 time units (1 bit duration)
            bit_index += 1
    return nrzl_signal # return the generated NRZ-L signal

def make_mlt3(bits): # function to generate MLT-3 signal from bits
    mlt3_signal = []
    time = 0
    bit_index = 0
    level_index = 1
    levels = [0, 1, 0, -1] # define the MLT-3 signal levels
    level = levels[level_index]
    while(bit_index < len(bits)): # loop through each bit and generate the corresponding signal level
        if(time % 1 == 0):
            if bits[bit_index] == 1: # if the bit is 1, change the signal level to the next level in the MLT-3 sequence
                level_index = (level_index + 1) % len(levels) # wrap around to the beginning of the levels list if we reach the end
                level = levels[level_index]
        mlt3_signal.append([time,level])
        time+=1/16
        if(time % 1 == 0):
            bit_index += 1
    return mlt3_signal

def make_diffmanch(bits): # function to generate Differential Manchester signal from bits
    diffmanch_signal = []
    time = 0
    prev_signal = 1
    signal = 0
    bit_index = 0
    while (bit_index < len(bits)):
        if (time%(1/2) == 0): # if time is integer or half val change
            signal = -prev_signal
        if (time%(1) == 0): # if time is integer override depending on bit val
            if bits[bit_index] == 1:
                signal = prev_signal
            else:
                signal = -prev_signal
        diffmanch_signal.append([time,signal])
        time+=1/16
        prev_signal = signal
        if(time % 1 == 0):
            bit_index += 1
    return diffmanch_signal

def transitions(signal_stream):
    stream_index = 0
    stream_length_bits = len(signal_stream)/16
    prev_signal = 1
    num_tranistions = 0
    longest_no_transition = 0
    curr_no_trans_run = 0
    while (stream_index < len(signal_stream)): # For every elt in stream
        if signal_stream[stream_index][1] != prev_signal: #If the value is different from previous
            num_tranistions += 1 # Mark tranistion
            prev_signal = signal_stream[stream_index][1] # New previous
            if (curr_no_trans_run > longest_no_transition): #If No transition run record is beat update
                longest_no_transition = curr_no_trans_run
            curr_no_trans_run = 1 #Reset no tranistion record
        else:
            curr_no_trans_run += 1
        stream_index +=1
    if (curr_no_trans_run > longest_no_transition): # Final no transition check
        longest_no_transition = curr_no_trans_run
    average_trans_per_bit = num_tranistions / stream_length_bits
    bit_period_longest_nt = longest_no_transition / 16
    return [num_tranistions, average_trans_per_bit, bit_period_longest_nt]

def dc_mean(signal): # function to calculate the DC mean of a signal
    accumulated_value = 0
    for symbol in signal:
        accumulated_value += symbol[1] # sum the signal levels
    return accumulated_value/len(signal) # return the average of the signal levels

def normalize_average_power(R, signal): # function to calculate the normalized average power of a signal
    accumulated_value = 0
    for symbol in signal:
        accumulated_value += (symbol[1] ** 2)/R # sum the squares of the signal levels divided by R
    return accumulated_value / (len(signal) )

   
def plot_waveform(signal, bits, title):
    import matplotlib.pyplot as plt
    from matplotlib.ticker import MultipleLocator
    times = [point[0] for point in signal]
    values = [point[1] for point in signal]
    fig, ax = plt.subplots()
    ax.xaxis.set_major_locator(MultipleLocator(1))
    ax.grid(axis='y', linestyle=':', color='gray', alpha=0.7)
    ax.step(times, values, where='post')
    ax.set_title(title)
    ax.set_xlabel('Time')
    ax.set_ylabel('Signal Level')
    ax.set_xlim(0, len(bits))
    ax2 = ax.twiny()
    ax2.set_xlim(ax.get_xlim())
    ax2.set_xticks([i + 0.5 for i in range(len(bits))])
    ax2.set_xticklabels(bits)
    ax2.set_xlabel("Bit Sequence")
    ax.grid(axis='x')
    plt.savefig(title + ".png", bbox_inches="tight")
    plt.close()

def decode_nrzl(signal): # function to decode NRZ-L signal back into bits
    # error flags: not 1 or -1 throughout bit
    bits = []
    avg_level = 0
    nrzl_error_flag_non_constant_level = False
    for chunk in range(len(signal)//16): # loop through each bit (16 samples per bit)
        avg_level = 0
        for i in range(16):
            avg_level += signal[chunk * 16 + i][1]
        avg_level /= 16 # average the signal levels for the current bit
        if(avg_level != 1 and avg_level != -1): # if the average level is not 1 or -1, set the error flag
            nrzl_error_flag_non_constant_level = True
        if(avg_level > 0):
            bits.append(1)
        else:
            bits.append(0)
    return bits, nrzl_error_flag_non_constant_level


def decode_mlt3(signal): # function to decode MLT-3 signal back into bits
    bits = []
    prev_level = 1
    levels=[0, 1, 0, -1]
    level_index = 1
    mlt3_error_flag_multiple_level_transitions = False
    mlt3_error_flag_non_constant_level = False
    for chunk in range(len(signal)//16): # loop through each bit (16 samples per bit)
            avg_level = 0
            for i in range(16):
                avg_level += signal[chunk * 16 + i][1]
            avg_level /= 16
            for i in range(16):
                if signal[chunk * 16 + i][1] != avg_level: # if any sample in the current bit does not match the average level, set the error flag
                    mlt3_error_flag_non_constant_level = True
            if(avg_level != prev_level): # if the average level has changed from the previous bit, it means a transition
                if(avg_level != levels[(level_index + 1) % len(levels)]): # if the average level is not the next expected level in the MLT-3 sequence, set the error flag
                    mlt3_error_flag_multiple_level_transitions = True
                bits.append(1)
                level_index = (level_index + 1) % len(levels)
            else:
                bits.append(0)
            prev_level = avg_level
    return bits, [mlt3_error_flag_multiple_level_transitions, mlt3_error_flag_non_constant_level]

def decode_diffmanch(signal): # function to decode Differential Manchester signal back into bits
    bits = []
    prev_avg = 1
    diffmanch_error_flag_halfs_same_polarities = False
    for chunk in range(len(signal)//16):
        avg_first = 0
        avg_second = 0
        for i in range(8):
            avg_first += signal[chunk * 16 + i][1]
            avg_second += signal[chunk * 16 + i + 8][1]
        avg_first /= 8
        avg_second /= 8
        if avg_first * avg_second >= 0: # if both halves have the same polarity, set the error flag
            diffmanch_error_flag_halfs_same_polarities = True
        if avg_first * prev_avg > 0:
            bits.append(1)
        else:
            bits.append(0)
        prev_avg = avg_second
    return bits, diffmanch_error_flag_halfs_same_polarities

def calculate_error_rate(original_bits, decoded_bits): # function to calculate the error rate between the original bits and the decoded bits
    errors = sum(1 for o, d in zip(original_bits, decoded_bits) if o != d) # count the number of errors by comparing the original bits and the decoded bits
    return errors / len(original_bits)


def make_fft(signal): # function to compute the FFT of a signal
    signal = np.array(signal)
    time = signal[:, 0] # extract the time values from the signal
    voltage = signal[:, 1] # extract the voltage values from the signal
    length = len(voltage)
    dt = time[1] - time[0]
    frequencies = rfftfreq(length, dt) # compute the frequency bins for the FFT
    fft_values = rfft(voltage) # compute the FFT of the voltage values
    magnitude = np.abs(fft_values) / length
    return frequencies, magnitude

def plot_fft(frequencies, magnitude, title):
    plt.figure()
    plt.plot(frequencies, magnitude)
    plt.title(title)
    plt.xlabel('Frequency (Hz)')
    plt.ylabel('Magnitude')
    plt.grid()
    plt.savefig(title + ".png")
    plt.close()
    
    
#diffmanch_signal = make_diffmanch(bits_list)
#print(diffmanch_signal)



# Make the bitstreams
random_bits = [rng.getrandbits(1) for _ in range(3000)]
ones_only_bits = [1] * 128
zeroes_only_bits = [0] * 128
alterate_bits = [1,0] * 64
alterate_bytes = ([1] * 8 + [0] * 8) * 8
custom_bits = [1, 0, 0, 0 , 1, 0, 0, 0] * 16

test_streams = [
    ("Random", random_bits),
    ("All ones", ones_only_bits),
    ("All zeros", zeroes_only_bits),
    ("Alternating bits", alterate_bits),
    ("Alternating bytes", alterate_bytes),
    ("Custom", custom_bits),
]

# Set up encoding methods
encoding_methods = [
    ("NRZ-L", make_nrzl, decode_nrzl),
    ("MLT-3", make_mlt3, decode_mlt3),
    ("Differential Manchester", make_diffmanch, decode_diffmanch),
]

#Loop over every combination of bit stream and encoding scheme to get 18 Analyses
for stream_name, bits in test_streams:
    for method, encoder, decoder in encoding_methods:
        label = f"{method} on {stream_name}"
        signal = encoder(bits)
        decoded_bits, flags = decoder(signal)

        print(label)
        print("DC Mean:", dc_mean(signal))
        print("Avg Power:", normalize_average_power(1, signal))
        print("Tranisitions: [Total Number, Average per bit, longest run with no transistions]")
        print(transitions(signal))

        print("Errors: [Non-Constant Level] for NRZ-L, [Mib-bit Transistion] for Diff Manch, [Mult. Level Transistions, Non-Constant Level] for MLT-3")
        print(flags)
        print("Error Rate:", calculate_error_rate(bits, decoded_bits))
        print("")

        freqs, magnitude = make_fft(signal)
        plot_fft(freqs, magnitude, "FFT of " + label)
        # Plot just first 16 bits (256 samples) of signal for readability
        plot_waveform(signal[:16 * 16], bits[:16], "First 16 Sent Bits of " + label)

