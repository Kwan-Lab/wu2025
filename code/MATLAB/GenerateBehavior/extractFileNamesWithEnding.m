function [fileNames]= extractFileNamesWithEnding(folderPath, fileEnding)

    % Get a list of all files and folders in the current directory
    files = dir(fullfile(folderPath, '**', ['*' fileEnding]));
    
    % Extract the file names with the specified ending
    fileNames = fullfile({files.folder}, {files.name});
    
    % Remove folders from the file names list
    fileNames = fileNames(~[files.isdir]);


end