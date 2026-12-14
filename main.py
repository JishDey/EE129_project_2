import random
import matplotlib.pyplot as plt
import numpy as np
rng = random.Random(742)
from scipy.fft import rfft, rfftfreq

def make_nrzl(bits):
    nrzl_signal = []
    time = 0
    bit_index = 0
    while(bit_index < len(bits)):
        nrzl_signal.append([time,1] if bits_list[bit_index] == 1 else [time,-1])
        time+=1/16
        if(time % 1 == 0):
            bit_index += 1
    return nrzl_signal

def make_mlt3(bits):
    mlt3_signal = []
    time = 0
    bit_index = 0
    level_index = 1
    levels = [0, 1, 0, -1]
    level = levels[level_index]
    while(bit_index < len(bits)):
        if(time % 1 == 0):
            if bits[bit_index] == 1:
                level_index = (level_index + 1) % len(levels)
                level = levels[level_index]
        mlt3_signal.append([time,level])
        time+=1/16
        if(time % 1 == 0):
            bit_index += 1
    return mlt3_signal

def make_diffmanch(bits):
    diffmanch_signal = []
    time = 0
    prev_signal = 1
    signal = 0
    bit_index = 0
    while (bit_index < len(bits)):
        if (time%(1/2) == 0): #If time is integer or half val change
            signal = -prev_signal
        if (time%(1) == 0): #If time is integer override depending on bit val
            if bits_list[bit_index] == 1:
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

def dc_mean(signal):
    accumulated_value = 0
    for symbol in signal:
        accumulated_value += symbol[1]
    return accumulated_value/len(signal)

def normalize_average_power(R, signal):
    accumulated_value = 0
    for symbol in signal:
        accumulated_value += (symbol[1] ** 2)/R
    return accumulated_value / (len(signal) / 16)

   
def plot_waveform(signal, title):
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
    ax.set_xlim(0, len(bits_list))
    ax2 = ax.twiny()
    ax2.set_xlim(ax.get_xlim())
    ax2.set_xticks([i + 0.5 for i in range(len(bits_list))])
    ax2.set_xticklabels(bits_list)
    ax2.set_xlabel("Bit Sequence")
    ax.grid(axis='x')
    plt.show()

def decode_nrzl(signal):
    # error flags: not 1 or -1 throughout bit
    bits = []
    avg_level = 0
    nrzl_error_flag_non_constant_level = False
    for chunk in range(len(signal)//16):
        avg_level = 0
        for i in range(16):
            avg_level += signal[chunk * 16 + i][1]
        avg_level /= 16
        if(avg_level != 1 and avg_level != -1):
            nrzl_error_flag_non_constant_level = True
        if(avg_level > 0):
            bits.append(1)
        else:
            bits.append(0)
    return bits, nrzl_error_flag_non_constant_level


def decode_mlt3(signal):
    bits = []
    prev_level = 1
    levels=[0, 1, 0, -1]
    level_index = 1
    mlt3_error_flag_multiple_level_transitions = False
    mlt3_error_flag_non_constant_level = False
    for chunk in range(len(signal)//16):
            avg_level = 0
            for i in range(16):
                avg_level += signal[chunk * 16 + i][1]
            avg_level /= 16
            for i in range(16):
                if signal[chunk * 16 + i][1] != avg_level:
                    mlt3_error_flag_non_constant_level = True
            if(avg_level != prev_level):
                if(avg_level != levels[(level_index + 1) % len(levels)]):
                    mlt3_error_flag_multiple_level_transitions = True
                bits.append(1)
                level_index = (level_index + 1) % len(levels)
            else:
                bits.append(0)
            prev_level = avg_level
    return bits, [mlt3_error_flag_multiple_level_transitions, mlt3_error_flag_non_constant_level]

def decode_diffmanch(signal):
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
        if avg_first * avg_second >= 0:
            diffmanch_error_flag_halfs_same_polarities = True
        if avg_first * prev_avg > 0:
            bits.append(1)
        else:
            bits.append(0)
        prev_avg = avg_second
    return bits, diffmanch_error_flag_halfs_same_polarities

def calculate_error_rate(original_bits, decoded_bits):
    errors = sum(1 for o, d in zip(original_bits, decoded_bits) if o != d)
    return errors / len(original_bits)


def make_fft(signal):
    signal = np.array(signal)
    time = signal[:, 0]
    voltage = signal[:, 1]
    length = len(voltage)
    dt = time[1] - time[0]
    frequencies = rfftfreq(length, dt)
    fft_values = rfft(voltage)
    magnitude = np.abs(fft_values) / length
    return frequencies, magnitude

def plot_fft(frequencies, magnitude, title):
    plt.figure()
    plt.plot(frequencies, magnitude)
    plt.title(title)
    plt.xlabel('Frequency (Hz)')
    plt.ylabel('Magnitude')
    plt.grid()
    plt.show()
    
    
#diffmanch_signal = make_diffmanch(bits_list)
#print(diffmanch_signal)



# Make the bitstreams
random_bits = [rng.getrandbits(1) for _ in range(3000)]
ones_only_bits = [1] * 128
zeroes_only_bits = [1] * 128
alterate_bits = [1,0] * 64
alterate_bytes = ([1] * 8 + [0] * 8) * 8
custom_bits = [1, 0, 0, 0 , 1, 0, 0, 0] * 16

test_streams =[random_bits, ones_only_bits, zeroes_only_bits, alterate_bits, alterate_bytes, custom_bits] 

# Set up encoding methods
encoding_methods = [
    ("NRZ-L", make_nrzl, decode_nrzl),
    ("MLT-3", make_mlt3, decode_mlt3),
    ("Differential Manchester", make_diffmanch, decode_diffmanch),
]

for stream in test_streams:
    for method, encoder, decoder in encoding_methods:
        signal = encoder(stream)

diffmanch_signal = make_diffmanch(bits_list)
print(dc_mean(diffmanch_signal))
print(normalize_average_power(1,diffmanch_signal))
print(transitions(diffmanch_signal))

make_nrzl_signal = make_nrzl(bits_list)
decoded_nrzl_bits, nrzl_error_flag = decode_nrzl(make_nrzl_signal)
print(decoded_nrzl_bits)
print(f"NRZ-L error flag: {nrzl_error_flag}")
print("")
make_mlt3_signal = make_mlt3(bits_list)
decoded_mlt3_bits, mlt3_error_flags = decode_mlt3(make_mlt3_signal)
print(decoded_mlt3_bits)
print(f"MLT-3 error flags: {mlt3_error_flags[0]}, {mlt3_error_flags[1]}")
print("")
make_diffmanch_signal = make_diffmanch(bits_list)
decoded_diffmanch_bits, diffmanch_error_flag = decode_diffmanch(make_diffmanch_signal)
print(decoded_diffmanch_bits)
print(f"Differential Manchester error flag: {diffmanch_error_flag}")
print("")
calculate_error_rate_nrzl = calculate_error_rate(bits_list, decoded_nrzl_bits)
calculate_error_rate_mlt3 = calculate_error_rate(bits_list, decoded_mlt3_bits)  
calculate_error_rate_diffmanch = calculate_error_rate(bits_list, decoded_diffmanch_bits)
print(f"Error rate for NRZ-L: {calculate_error_rate_nrzl}")
print(f"Error rate for MLT-3: {calculate_error_rate_mlt3}")
print(f"Error rate for Differential Manchester: {calculate_error_rate_diffmanch}")

make_fft_nrzl = make_fft(make_nrzl_signal)
make_fft_mlt3 = make_fft(make_mlt3_signal)
make_fft_diffmanch = make_fft(make_diffmanch_signal)

plot_fft(make_fft_nrzl[0], make_fft_nrzl[1], "FFT of NRZ-L Signal")
plot_fft(make_fft_mlt3[0], make_fft_mlt3[1], "FFT of MLT-3 Signal")
plot_fft(make_fft_diffmanch[0], make_fft_diffmanch[1], "FFT of Differential Manchester Signal")
plot_waveform(make_nrzl_signal, "NRZ-L Signal")
plot_waveform(make_mlt3_signal, "MLT-3 Signal")
plot_waveform(make_diffmanch_signal, "Differential Manchester Signal")

