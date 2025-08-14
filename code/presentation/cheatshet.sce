active_buttons = 3;	#how many response buttons in scenario
button_codes = 1,2,3;
#target_button_codes = 1,2,3;
# write_codes = true;	#using analog output port to sync with electrophys
response_logging = log_all;	#log all trials
response_matching = simple_matching;	#response time match to stimuli

begin;
begin_pcl;


input_file f=new input_file;
array<string> lines[0];
string path="C:\\Users\\KWANLAB\\Desktop\\Presentation\\hONGLI\\matchingPennies\\zscore_pvalue_cheatsheet.txt";
f.open(path);
string line=f.get_line();
loop until !f.last_succeeded() begin
	lines.add(line);
	line=f.get_line();
end;

array<double> pValueList[0];
loop int i=1 until i>lines.count() begin
	array<string> words[0];
	lines[i].split(" ", words);
	loop int word=1 until word>words.count() begin
		if (words[word] != "") then
			pValueList.add(double(words[word]));
		end;
		word=word+1;
	end;
	i=i+1;
end;
			
int LineIndex = parameter_window.add_parameter("pvalue");
parameter_window.set_parameter(LineIndex, string(pValueList.count()));

