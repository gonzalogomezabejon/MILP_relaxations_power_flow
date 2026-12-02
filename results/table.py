
from matplotlib import pyplot as plt


def get_data(filenames):
	data = {}
	for filenm in filenames:
		with open(filenm, 'r') as f:
			txt = f.read().split('\n')
		fields = txt[0].split('\t')[1:]
		cases = {line[:line.find('\t')]: line.split('\t')[1:] for line in txt[1:]}
		for case in cases:
			if case not in data:
				data[case] = {}
			for (field, value) in zip(fields, cases[case]):
				data[case][field] = float(value)
	max_fields = max([len(data[case].keys()) for case in data])
	data = {case:data[case] for case in data if len(data[case].keys()) == max_fields}
	return data

def julia_results():
	modes = ['typ', 'api', 'sad']
	table = '\\begin{tabular}{|c|cc|cc|}\\\\\\hline\n'
	table += 'Case & SOC gap & SOC time & SDP gap & SDP time \\\\\\hline\n'
	for mode in modes:
		data = get_data(['results_julia_'+mode+'.txt'])
		table += '\\hline\n'
		for case in data:
			soc_gap = 100-100*data[case]['objective_soc_ipopt']/data[case]['objective_search_ipopt']
			sdp_gap = 100-100*data[case]['objective_sdp_mosek']/data[case]['objective_search_ipopt']
			table += case+' & %.2f\\%% '%soc_gap + '& %.1f'%data[case]['time_soc_ipopt'] + ' & %.2f\\%% '%sdp_gap + '& %.1f \\\\\\hline\n'%data[case]['time_sdp_mosek']
	return table.replace('_', '\\_')

def latex_table(data, fields, gaps = 1, baseline = 'objective_search_ipopt', timeout=3600):
	table = '\\begin{tabular}{|c|%s|}\\hline\n'%('c'*len(fields.keys()))
	table += 'Case & '+' & '.join([fields[ff] for ff in fields])+'\\hline'
	for case in data:
		table = table + '\\\\\n%s '%case[4:].replace('_', '\\_')
		all_objectives = [100*(data[case][baseline]-data[case][field])/data[case][baseline] for field in fields if 'objective' in field]
		minimal = 0 if not all_objectives else min(all_objectives)
		for field in fields:
			if field not in data[case]:
				table = table + '& - '
			else:
				if 'objective' in field:
					if gaps:
						gap = 100*(data[case][baseline]-data[case][field])/data[case][baseline]
						if gap == minimal:
							table = table + '& \\textbf{%.2f\\%%}'%gap
						else:
							table = table + '& %.2f\\%% '%gap
					else:
						table = table + '& %.2f '%data[case][field]
				elif 'time' in field:
					table = table + ('& timeout ' if data[case][field] > timeout else '& %.1f '%data[case][field])
					
	return table.replace('\\hline\\\\', '\\\\\\hline')+'\\\\\\hline\n\\end{tabular}'


def chart(data, cases, fields, gaps=1, baseline='objective_search_ipopt', timelogscale = 1, ytitle = "", suffix=""):
	lines = {}
	for case in cases:
		lines[case] = {}
		for field in fields:
			number, name = fields[field]
			if name not in lines[case]:
				lines[case][name] = {}
			if field not in data[case+suffix]:
				pass # table = table + '& - '
			else:
				if 'objective' in field:
					if gaps:
						gap = 100*(data[case+suffix][baseline]-data[case+suffix][field])/data[case+suffix][baseline]
						lines[case][name][number] = gap
					else:
						lines[case][name][number] = data[case+suffix][field]
				elif 'time' in field:
					lines[case][name][number] = data[case+suffix][field]

	fig, ax1 = plt.subplots()
	if timelogscale:
		ax1.set_yscale('log')
	# ax2 = ax1.twinx()
	ax1.set_xlabel("Binary variables per constraint (v)")
	ax1.set_ylabel(ytitle)
	ax1.set_xticks([6,7,8,9])
	plt.grid(1, ls='--')
	# ax2.set_ylabel()
	for case in cases:
		for name in lines[case]:
			if 'Compact' in name:
				xx = sorted([number for number in lines[case][name]])
				# print (xx, [lines[case][name][number] for number in xx])
				ax1.plot(xx, [lines[case][name][number] for number in xx], '-', label = case[4:])
	# print (plt.rcParams)
	ax1.set_prop_cycle(plt.rcParams['axes.prop_cycle'])
	for case in cases:
		for name in lines[case]:
			if 'CDC' in name:
				xx = sorted([number for number in lines[case][name]])
				ax1.plot(xx, [lines[case][name][number] for number in xx], '--')
	plt.legend()
	plt.show()
	plt.close()

	fig, ax1 = plt.subplots()
	# ax1.axis([5.85, 9.15, 10**(-0.65), 10**(1.65)])
	ax1.set_xticks([6,7,8,9])
	ax1.set_yscale('log')
	plt.grid(1, 'both', ls='--')
	from matplotlib.ticker import ScalarFormatter
	ax1.yaxis.set_major_formatter(ScalarFormatter())
	# ax2 = ax1.twinx()
	ax1.set_xlabel("Binary variables per constraint (v)")
	ax1.set_ylabel("Speedup of compact formulation")
	# ax2.set_ylabel()
	for case in cases:
		xx = sorted([number for number in lines[case][name] if max(lines[case]['CDC'][number], lines[case]['Compact'][number])<36000])
		# print (xx, [lines[case][name][number] for number in xx])
		ax1.plot(xx, [lines[case]['CDC'][number]/lines[case]['Compact'][number] for number in xx], label = case[4:])
	# print (plt.rcParams)
	plt.legend()
	plt.show()
	plt.close()

def multiple_chart(data, timelogscale = 1, ytitle = ""):
	fig, ax1 = plt.subplots()
	# ax1.axis([5.85, 9.15, 10**(-0.65), 10**(1.65)])
	ax1.set_xticks([6,7,8,9])
	ax1.set_yscale('log')
	plt.grid(1, 'both', ls='--')
	from matplotlib.ticker import ScalarFormatter
	ax1.yaxis.set_major_formatter(ScalarFormatter())
	# ax2 = ax1.twinx()
	ax1.set_xlabel("Binary variables per constraint (v)")
	ax1.set_ylabel("Speedup of compact formulation")
	# ax2.set_ylabel()
	for ii in range(len(data)):
		cases = data[ii]
		for case in cases:
			xx = sorted([number for number in [6,7,8,9] if max(cases[case]['CDC_%d time'%number], cases[case]['Compact_%d time'%number])<36000])
			# print (xx, [lines[case][name][number] for number in xx])
			color = ['green', 'red', 'blue'][ii]
			ax1.plot(xx, [cases[case]['CDC_%d time'%number]/cases[case]['Compact_%d time'%number] for number in xx], color = color)#label = case[4:])
	custom_lines = [plt.Line2D([0], [0], color='green', lw=2), plt.Line2D([0], [0], color='red', lw=2), plt.Line2D([0], [0], color='blue', lw=2)]
	plt.legend(custom_lines, ['Normal operating conditions', 'Congested operating conditions', 'Small angle differences'])
	# print (plt.rcParams)
	# plt.legend()
	plt.show()
	plt.close()


if __name__ == '__main__':
	print(julia_results())
	sys.exit()
	fields_gap = {'objective_soc_ipopt': 'SOCP', 'objective_sdp_mosek': 'SDP',
	    # 'CDC_7 objective': 'CDC (7)', 'Compact_7 objective': 'Compact (7)', 'CDC_8 objective': 'CDC (8)',
	    # 'Compact_8 objective': 'Compact (8)', 'CDC_9 objective': 'CDC (9)', 'Compact_9 objective': 'Compact (9)'}
	    'CDC_9 objective': 'CDC MIP', 'Compact_9 objective': 'Compact MIP'}
	fields_time = {'CDC_7 time': 'CDC (7)', 'Compact_7 time': 'Compact (7)', 'CDC_8 time': 'CDC (8)',
		'Compact_8 time': 'Compact (8)', 'CDC_9 time': 'CDC (9)', 'Compact_9 time': 'Compact (9)'}
	fields_time = {'CDC_7 time': 'CDC (7)', 'CDC_8 time': 'CDC (8)', 'CDC_9 time': 'CDC (9)',
		'Compact_7 time': 'Compact (7)', 'Compact_8 time': 'Compact (8)', 'Compact_9 time': 'Compact (9)'}
	fields_time = {'CDC_6 time': 'CDC (6)', 'Compact_6 time': 'Compact (6)', 'CDC_7 time': 'CDC (7)', 'Compact_7 time': 'Compact (7)',
		'CDC_8 time': 'CDC (8)', 'Compact_8 time': 'Compact (8)', 'CDC_9 time': 'CDC (9)', 'Compact_9 time': 'Compact (9)'}
	fields_gap = {'objective_soc_ipopt': 'SOCP', 'objective_sdp_mosek': 'SDP',
	    'CDC_6 objective': 'CDC (6)', 'Compact_6 objective': 'Compact (6)', 'CDC_7 objective': 'CDC (7)', 'Compact_7 objective': 'Compact (7)',
	    'CDC_8 objective': 'CDC (8)', 'Compact_8 objective': 'Compact (8)', 'CDC_9 objective': 'CDC (9)', 'Compact_9 objective': 'Compact (9)'}

	# mydata = get_data(['results_julia_typ.txt', 'mip_tree_typ.txt'])
	sad_data = get_data(['results_julia_sad.txt', 'cdc_compact_sad.txt'])
	api_data = get_data(['results_julia_api.txt', 'cdc_compact_api.txt'])
	typ_data = get_data(['results_julia_typ.txt', 'cdc_compact_typ.txt'])
	
	print(latex_table(api_data, fields_gap, timeout=36000))
	print(latex_table(api_data, fields_time, timeout=36000))
	cases = ['case3_lmbd', 'case5_pjm', 'case6_c', 'case6_ww', 'case9_wscc', 'case14_ieee', 'case24_ieee_rts', 'case30_as', 'case30_ieee']
	fields = {'CDC_6 time': (6, 'CDC'), 'CDC_7 time': (7, 'CDC'), 'CDC_8 time': (8, 'CDC'), 'CDC_9 time': (9, 'CDC'),
		'Compact_6 time': (6, 'Compact'), 'Compact_7 time': (7, 'Compact'), 'Compact_8 time': (8, 'Compact'), 'Compact_9 time': (9, 'Compact')}
	# chart(sad_data, cases, fields, ytitle = "Solving time (seconds)", suffix="__sad")
	chart(typ_data, cases, fields, ytitle = "Solving time (seconds)", suffix="")
	# fields = {'CDC_6 objective': (6, 'CDC'), 'CDC_7 objective': (7, 'CDC'), 'CDC_8 objective': (8, 'CDC'), 'CDC_9 objective': (9, 'CDC'),
	# 	'Compact_6 objective': (6, 'Compact'), 'Compact_7 objective': (7, 'Compact'), 'Compact_8 objective': (8, 'Compact'), 'Compact_9 objective': (9, 'Compact')}
	# chart(mydata, cases, fields, ytitle = "Optimality gap (%)")
	# print(typ_data)
	multiple_chart([typ_data, api_data, sad_data])
else:
	fields_tb = {'objective_soc_ipopt': 'SOC Gap', 'objective_sdp_mosek': 'SDP Gap', 'time_sdp_mosek': 'SDP Time', 'Helix7 objective': 'Gap (7)',
		'Helix7 time': 'Time (7)', 'Helix8 objective': 'Gap (8)', 'Helix8 time': 'Time (8)', 'Helix9 objective': 'Gap (9)', 'Helix9 time': 'Time (9)'}
	fields_angle = {'Helix6 objective': 'Value (6)', 'Helix6 time': 'Time (6)', 'Helix7 objective': 'Value (7)', 'Helix7 time': 'Time (7)',
		'Helix8 objective': 'Value (8)', 'Helix8 time': 'Time (8)', 'Helix9 objective': 'Value (9)', 'Helix9 time': 'Time (9)'}
	print ('\n'+'#'*20 + 'TYP Gaps' + '#'*20 + '\n')
	filenames = ['results_julia_typ.txt', 'mip_helix_depth_typ.txt']
	filenames = ['results_julia_typ.txt', 'mip_helix_angle_typ.txt']
	mydata = get_data(filenames)
	# print (mydata)
	print(latex_table(mydata, fields_tb))

	print ('\n'+'#'*20 + 'API Gaps' + '#'*20 + '\n')
	filenames = ['results_julia_api.txt', 'mip_helix_depth_api.txt']
	filenames = ['results_julia_api.txt', 'mip_helix_angle_api.txt']
	mydata = get_data(filenames)
	# print (mydata)
	print(latex_table(mydata, fields_tb))

	print ('\n'+'#'*20 + 'SAD Gaps' + '#'*20 + '\n')
	filenames = ['results_julia_sad.txt', 'mip_helix_depth_sad.txt']
	filenames = ['results_julia_sad.txt', 'mip_helix_angle_sad.txt']
	mydata = get_data(filenames)
	# print (mydata)
	print(latex_table(mydata, fields_tb))

	fields_pm = {'objective_search_ipopt': 'IPOPT Value', 'time_search_ipopt': 'IPOPT Time', 'objective_qc_ipopt': 'QC Value', 'time_qc_ipopt': 'QC Time',
		'objective_soc_ipopt': 'SOC Value', 'time_soc_ipopt': 'SOC Time', 'objective_sdp_mosek': 'SDP Value', 'time_sdp_mosek': 'SDP Time'}
	fields_dc = {'Helix6 objective': 'Value (6)', 'Helix6 time': 'Time (6)', 'Helix7 objective': 'Value (7)', 'Helix7 time': 'Time (7)',
		'Helix8 objective': 'Value (8)', 'Helix8 time': 'Time (8)', 'Helix9 objective': 'Value (9)', 'Helix9 time': 'Time (9)'}

	print ('\n'+'#'*20 + 'TYP Values' + '#'*20 + '\n')
	filenames = ['results_julia_typ.txt', 'mip_helix_depth_typ.txt']
	mydata = get_data(filenames)
	print(latex_table(mydata, fields_pm, 0))
	print(latex_table(mydata, fields_dc, 0))
	print ('\n'+'#'*20 + 'API Values' + '#'*20 + '\n')
	filenames = ['results_julia_api.txt', 'mip_helix_depth_api.txt']
	mydata = get_data(filenames)
	print(latex_table(mydata, fields_pm, 0))
	print(latex_table(mydata, fields_dc, 0))
	print ('\n'+'#'*20 + 'SAD Values' + '#'*20 + '\n')
	filenames = ['results_julia_sad.txt', 'mip_helix_depth_sad.txt']
	mydata = get_data(filenames)
	print(latex_table(mydata, fields_pm, 0))
	print(latex_table(mydata, fields_dc, 0))
	# print(latex_table(mydata, ['Helix6 objective', 'Helix6 time', 'Helix7 objective', 'Helix7 time', 'Helix8 objective', 'Helix8 time', 'Helix9 objective', 'Helix9 time'], 0))
