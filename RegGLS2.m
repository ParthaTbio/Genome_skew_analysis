function [R2, n, slope, SE] =  RegGLS2(data,catX,intX,C,bootflag,alpha,reps)

% This code is provided by Professor Theodore Garland please cite the
% following

% Citation:
% Lavin, S. R., W. H. Karasov, A. R. Ives, K. M. Middleton, and T. Garland,
% 	  Jr. 2008. Morphometrics of the avian small intestine, compared with non-flying
% 	  mammals: a phylogenetic approach.  Physiological and Biochemical
% 	  Zoology 81:526-550.

%catX contains
% row 1: number of the categorical variable
% row 2: number of corresponding variables (= categories-1)
% row 3: index of the first value of the categorical variable

%intX contains
% col 1 and 2: interaction variables
% col 3: index of the first value of the interaction variable
% col 4: number of variables (categories - 1)

% number of tips and variables
[n p]=size(data);
Y=data(:,1);
X=data(:,2:end);
X=[ones(n,1) X];

fprintf('\n\nPhylogenetic Generalized Least Squares (GLS) analysis follows...\n\n');

V=C;
invV=V\eye(n);

fprintf('\nEstimated regression coefficients b0, b1, ... bn\n\n');

b=(X'*invV*X)\(X'*invV*Y);

e=Y-X*b;
efull=e;
MSE=e'*invV*e./(n-p);
s2b=MSE.*(X'*invV*X)^(-1);

s2=e'*invV*e./n;
lnlike=-.5*(n*log(2*pi*s2) + log(det(V)) + e'*invV*e/s2);

seb=diag(s2b).^(.5);
t_for_H0=b./seb;
F_for_H0=t_for_H0.^2;

a=(ones(n,1)'*invV*ones(n,1))\(ones(n,1)'*invV*Y);
SSTOTAL=(Y-a)'*invV*(Y-a);
SSE=e'*invV*e;
if p>1
	SSR=SSTOTAL-SSE;
	MSR=SSR/(p-1);
else
	SSR='0';
	MSR=SSR;
end
R2=1-(e'*invV*e)/((Y-a)'*invV*(Y-a));

if ~isempty(intX)
	numintX=sum(intX(:,4));
else
	numintX=0;
end

% lengthcat = number of categorical variables
if ~isempty(catX)
	lengthcat=length(catX(1,:));
else
	lengthcat=0;
	catX=[-1;0;-1];
end

fprintf('Main Effects \n');
fprintf('Var\t\tCoef\t\t\tSE\t\tt for H0\t\tF_for_H0 \n');
catcounter=1;
varcounter=0;
i=1;
while i <= p-numintX
	if ~ismember(varcounter,catX(1,:))
		if varcounter==0
			fprintf('%s\t','Y_int');
		else		
			fprintf('%s\t\t',num2str(varcounter));
		end
		fprintf('%.6d\t\t%.6d\t%.6d\t%.6d\t',...
			[b(i) seb(i) t_for_H0(i) F_for_H0(i)]);
		i=i+1;
		fprintf('\n');
	else
		for j=1:catX(2,catcounter)
			fprintf('%s\t\t',[num2str(varcounter) '(' num2str(j) ')']);
			fprintf('%.6d\t\t%.6d\t%.6d\t%.6d\t',[b(i) seb(i) t_for_H0(i) F_for_H0(i)]);
			fprintf('\n');
			i=i+1;
		end
		catcounter=catcounter+1;
	end			
	varcounter=varcounter+1;
end
fprintf('\n');

intXcounter=[];
[rintX cintX]=size(intX);
for i=1:rintX
	intXcounter=[intXcounter;intX(i,1:3)];
	for j=2:intX(i,4)
		intXcounter=[intXcounter;intX(i,1:3)];
	end
end


%% appended 
    df = n-p;
    p_val = 2 * (1 - tcdf(abs(t_for_H0(2)), df));
    slope = b(2);
    SE = seb(2);
	
%% 
%%%%%%%%%
if ~isempty(intX)
	fprintf('Interactions \n');
	fprintf('VarX1\tVarX2\t\tb\t\t\tSE\t\t\t\t\tt for H0\t\tF_for_H0 \n');
	for i=1:numintX,
		fprintf('%.0d\t\t%.0d\t\t\t%.6d\t%.6d\t%.6d\t%.6d',...
			[intXcounter(i,1) intXcounter(i,2) b(i+p-numintX) seb(i+p-numintX) t_for_H0(i+p-numintX) F_for_H0(i+p-numintX)]);
		fprintf('\n');
		end;
	fprintf('\n');
end
fprintf('%s\t',['For all t-tests, df = ',num2str(n-p)]);
fprintf('\n\nNote: For all analyses, df may be fewer if your phylogeny contains soft\n')
fprintf('     polytomies (see Purvis and Garland. 1993. Syst. Biol. 42:569-575;\n')
fprintf('     Garland and Diaz-Uriarte. 1999. Syst. Biol. 48:547-558).\n');

% R2
fprintf('\n\nTotal Sum of Squares = %.6s\n', SSTOTAL);
fprintf('Error Sum of Squares = %.6s\n', SSE);
fprintf('Model Sum of Squares = %.6s\n', SSR);
fprintf('Model Mean Squares = %.6s\n', MSR);

fprintf('R-squared for model = %.6g\n', R2);
fprintf('[R-squared calculated as in eq (2.3.16), p. 32, Judge et al. 1985]\n');

fprintf('\nln ML Likelihood = %.6g\n', lnlike);

% par = number of parameters = p (regression coefficients) + 1 (variance)
par=p+1;
fprintf('\nAkaike Information Criterion statistic (smaller is better):\n');
fprintf('AIC (-2*ln ML Likelihood + 2*number of parameters[p]) = %.6g\n', -2*lnlike + 2*par);
fprintf('AICc (-2*ln MLL + 2*p*n/(n-p-1) = %.6g\n', -2*lnlike + 2*par*n/(n-par-1));
fprintf('Note: To our knowledge application of AICc to regression with parameters in the covariance\n');
fprintf('   matrix has not been theoretically justified, but we suspect it is less biased than AIC.\n');

if lengthcat>0
	fprintf('\nStatistics for categorical variables \n');

	partials=[];
	for i=1:lengthcat
		cX=X(:,[1:catX(3,i),catX(3,i)+catX(2,i)+1:end]);
		cb=(cX'*invV*cX)\(cX'*invV*Y);

		e=Y-cX*cb;
		cSSE=e'*invV*e;
		cSSR=SSTOTAL-cSSE;
		pSSR=SSR-cSSR;
		pMSR=pSSR/(length(X(1,:))-length(cX(1,:)));
		partials=[partials; pSSR pMSR/MSE];
	end
	
	fprintf('Main Effects \n');
	fprintf('CatVar\t\textraSSR\t\tpartial_F_for_H0\tdf \n');
	for i=1:lengthcat
		fprintf('%.0d\t\t\t%.6d\t%.6d\t\t%.0d\t%.0d',[catX(1,i) partials(i,1) partials(i,2) catX(2,i) n-p]);
		fprintf('\n');
	end
	fprintf('\n');
	
	if ~isempty(intX)
		
		index=intX(find(ismember(catX(1,:),intX(:,1)) | ismember(catX(1,:),intX(:,2))),:);
		if ~isempty(index)
		
			partials=[];
			for i=1:length(index(:,1))
				cX=X(:,[1:intX(i,3),intX(i,3)+intX(i,4)+1:end]);
				cb=(cX'*invV*cX)\(cX'*invV*Y);

				e=Y-cX*cb;
				cSSE=e'*invV*e;
				cSSR=SSTOTAL-cSSE;
				pSSR=SSR-cSSR;
				pMSR=pSSR/(length(X(1,:))-length(cX(1,:)));
				partials=[partials; pSSR pMSR/MSE];
			end

			fprintf('Interactions \n');
			fprintf('Var1\t\tVar2\textraSSR\t\tF_for_H0\t\tdf\n');
			for i=1:length(index(:,1))
				fprintf('%.0d\t\t%.0d\t\t%.6d\t%.6d\t%.0d\t%.0d',...
					[index(i,1) index(i,2) partials(i,1) partials(i,2) intX(i,4) n-p]);
				fprintf('\n');
			end
			fprintf('\n');
			
			partials=[];
			for i=1:length(index(:,1))
				
				catVars=sort(intX(i,1:2));
				if ismember(catX(1,:),catVars(1))		
					i1=find(catX(1,:)==catVars(1));
					step1=[catX(3,i1) catX(3,i1)+catX(2,i1)];
				else
					if ~isempty(find(catX(1,:)<catVars(1)))
						addsteps=sum(catX(2,find(catX(1,:)<catVars(1)))-1);
					else
						addsteps=0;
					end
					step1=addsteps+[catVars(1) catVars(1)];
				end
				if ismember(catX(1,:),catVars(2))		
					i2=find(catX(1,:)==catVars(2));
					step2=[catX(3,i2) catX(3,i2)+catX(2,i2)];
				else
					if ~isempty(find(catX(1,:)<catVars(2)))
						addsteps=sum(catX(2,find(catX(1,:)<catVars(2)))-1);
					else
						addsteps=0;
					end
					step2=addsteps+[catVars(2) catVars(2)];
				end
	
				cX=X(:,[1:step1(1),step1(2)+1:step2(1),...
					step2(2)+1:intX(i,3),intX(i,3)+intX(i,4)+1:end]);
				cb=(cX'*invV*cX)\(cX'*invV*Y);

				e=Y-cX*cb;
				cSSE=e'*invV*e;
				cSSR=SSTOTAL-cSSE;
				pSSR=SSR-cSSR;
				pMSR=pSSR/(length(X(1,:))-length(cX(1,:)));
				partials=[partials; pSSR pMSR/MSE];
			end
			fprintf('Main Effects and Interactions together\n');
			fprintf('Var1\t\tVar2\textraSSR\t\tF_for_H0\t\tdf\n');
			for i=1:length(index(:,1))
				fprintf('%.0d\t\t%.0d\t\t%.6d\t%.6d\t%.0d\t%.0d',...
					[index(i,1) index(i,2) partials(i,1) partials(i,2) ...
						step1(2)-step1(1)+step2(2)-step2(1)+intX(i,4) n-p]);
				fprintf('\n');
			end
			fprintf('\n');
		end
	end
end

fprintf('\nCovariance matrix of regression parameters: \n%.6s');
Cov_Matrix=s2b

% MSE
fprintf('\nRate of evolution (MSE; Garland and Ives [2000], eq. B3) = %.6s\n', MSE);
fprintf('Standard Error of the Estimate = %.6s\n\n', MSE^.5);

% Output of GLS Residuals.
% Note:  This code produces and saves the GLS residuals.  The GLS residuals can only be used
% to check for normality and outliers.  They cannot be used for other standard regression diagnostics,
% such as plotting versus the independent variables to check for linearity and homoscedasticity.
% The GLS residuals also cannot be used for any other sorts of simple tests!

[T L TT]=svd(MSE*V);
D=diag((diag(L).^-.5))*TT';
iD=T*L.^.5;

eGLS=D*efull;

% TempCholAnalysis;   %%%%%%%%%%%%%%%%%%%%%%%%%%

% save 'residGLSstd.txt' eGLS -ascii
% fprintf('\nResiduals of GLS regression saved as "residGLSstd.txt"\n');
fprintf('Warning: This file will overwrite any other file with the same name.\n');
fprintf('Warning:  The GLS residuals can only be used to check for normality and outliers.');
fprintf('\n          They cannot be used for other standard regression diagnostics, such as plotting');
fprintf('\n          versus the independent variables to check for linearity and homoscedasticity.');
fprintf('\n          Also note that GLS residuals need not sum to zero.');
fprintf('\nNote:  The GLS residuals are standardized by setting the determinant of the');
fprintf('\n       covariance matrix equal to one.');
fprintf('\n\n');

% Make histograms
% figure(1);
% numbins=round(length(eGLS)/2);
% hist(eGLS,numbins);
% xlabel('GLS Residuals');
% ylabel('count');
%title('intentionally left blank');

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% Bootstrapping %%%%%%%%%%%%%%%%%%%%%%%%%%%%
if bootflag
	btrue=b;

	bootlist=[];
	for t=1:reps
		E=eGLS(ceil(n*rand(n,1)));
		YY=X*btrue+iD*E;

		bootb=(X'*invV*X)\(X'*invV*YY);
		bootMSE=(YY-X*bootb)'*invV*(YY-X*bootb)./(n-p);
		
		% change for LS and GLS
		bootlist=[bootlist;bootb' bootMSE];
	end
	bootlist=real(bootlist);
	
	% obtain alpha% confidence intervals
	[bn, bc]=size(bootlist);
	bootconf=[];
	for jj=1:bc
		dd=bootlist(:,jj);
		dd=sort(dd);
		m=length(dd);
		ub=dd(ceil((1-.5*alpha)*m));
		lb=dd(floor(.5*alpha*m));
		meand=mean(dd);
		bootconf=[bootconf; lb meand ub];
	end

	fprintf('\nResults from parametric bootstrapping\n\n')
	fprintf('Var\t\tCoef\t\t\tlower 95%%\t\t mean \t\t\tupper 95%%\n');
	catcounter=1;
	varcounter=0;
	i=1;
	while i <= p-numintX
		if ~ismember(varcounter,catX(1,:))
			if varcounter==0
				fprintf('%s\t','Y_int');
			else		
				fprintf('%s\t\t',num2str(varcounter));
			end
			fprintf('\t\t%.6d\t%.6d\t%.6d\t%.6d\t',...
				[b(i) bootconf(i,1) bootconf(i,2) bootconf(i,3)]);
			i=i+1;
			fprintf('\n');
		else
			for j=1:catX(2,catcounter)
				fprintf('%s\t',[num2str(varcounter) '(' num2str(j) ')']);
				fprintf('%.6d\t%.6d\t%.6d\t%.6d\t',[b(i) bootconf(i,1) bootconf(i,2) bootconf(i,3)]);
				fprintf('\n');
				i=i+1;
			end
			catcounter=catcounter+1;
		end			
		varcounter=varcounter+1;
	end
	fprintf('\n');

	intXcounter=[];
	[rintX cintX]=size(intX);
	for i=1:rintX
		intXcounter=[intXcounter;intX(i,1:3)];
		for j=2:intX(i,4)
			intXcounter=[intXcounter;intX(i,1:3)];
		end
	end

	if ~isempty(intX)
		fprintf('Interactions \n');
		fprintf('VarX1\tVarX2\t\tCoef\t\t\tlower 95%%\t\t mean \t\t\tupper 95%%\n');
		for i=1:numintX,
			fprintf('%.0d\t\t%.0d\t\t\t%.6d\t%.6d\t%.6d\t%.6d',...
				[intXcounter(i,1) intXcounter(i,2) b(i+p-numintX) bootconf(i+p-numintX,1) ...
				bootconf(i+p-numintX,2) bootconf(i+p-numintX,3)])
			fprintf('\n');
			end
		fprintf('\n');
	end

	fprintf('\nCovariance matrix of parametric bootstrapped regression coefficients: \n%.6s');
	Cov_Matrix_boot=cov(bootlist(:,1:p))
	
	fprintf('\nMSE\t\t\t\tlower 95%%\t\t mean \t\t\tupper 95%%\n');
	fprintf('%.6s\t',[MSE bootconf(p+1,1) bootconf(p+1,2) bootconf(p+1,3)]);
	
	fprintf('\n\nBootstrapped parameters saved in the file bootParameters.txt');
	fprintf('\nColumns 1 to p are regression coefficients, and column p+1 is the MSE\n');	
	fprintf('Warning: This file will overwrite any other file with the same name.\n');
% 	save 'bootParameters.txt' bootlist -ascii
    
    


end